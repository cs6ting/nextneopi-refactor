"""Annotate small variants using a GTF transcriptome and its matching reference."""

from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from csv import DictReader
from dataclasses import dataclass, field, replace
from functools import cached_property, lru_cache
from gzip import open as gzip_open
from itertools import accumulate, chain, groupby
from multiprocessing import get_context
from pathlib import Path
import re
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from urllib.parse import quote

from pysam import FastaFile

from .cis_splice import GTF_ATTRIBUTE
from .coding_sequence import COMPLEMENT, translate
from .vep_proteins import PLUGIN_COLUMNS, _read_vcf, write_annotation_proteins


CSQ_FIELDS = (
    "Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature_type", "Feature", "BIOTYPE",
    "EXON", "INTRON", "HGVSc", "HGVSp", "cDNA_position", "CDS_position", "Protein_position",
    "Amino_acids", "Codons", "Existing_variation", "DISTANCE", "STRAND", "FLAGS", "SYMBOL_SOURCE",
    "HGNC_ID", "TSL", "HGVS_OFFSET",
)
SEVERITY = (
    ("HIGH", ("transcript_ablation", "exon_loss_variant", "splice_acceptor_variant", "splice_donor_variant",
              "stop_gained", "frameshift_variant", "stop_lost", "start_lost", "transcript_amplification",
              "feature_elongation", "feature_truncation")),
    ("MODERATE", ("inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant")),
    ("LOW", ("splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
             "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant",
             "start_retained_variant", "stop_retained_variant", "synonymous_variant")),
    ("MODIFIER", ("coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
                  "non_coding_transcript_exon_variant", "intron_variant", "NMD_transcript_variant",
                  "non_coding_transcript_variant", "coding_transcript_variant", "structural_variant",
                  "upstream_gene_variant", "downstream_gene_variant",
                  "intergenic_variant")),
)
IMPACT = {term: level for level, terms in SEVERITY for term in terms}
RANK = {term: index for index, term in enumerate(IMPACT)}
AA3 = dict(zip("ACDEFGHIKLMNPQRSTVWY*UX", (
    "Ala", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile", "Lys", "Leu", "Met", "Asn",
    "Pro", "Gln", "Arg", "Ser", "Thr", "Val", "Trp", "Tyr", "Ter", "Sec", "Xaa",
), strict=True))
TRANSCRIPT_ID = re.compile(r'(?<!\w)transcript_id\s+"([^"]+)"')
_GTF_GENE_TRANSCRIPT_PREFIX = re.compile(r'gene_id "[A-Za-z0-9_.:-]+"; transcript_id "([^"]+)"')


@dataclass
class TranscriptModel:
    chrom: str
    strand: str
    name: str
    metadata: dict[str, str] = field(default_factory=dict)
    tags: set[str] = field(default_factory=set)
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int, int]] = field(default_factory=list)
    stops: list[tuple[int, int]] = field(default_factory=list)
    mature_mirna: tuple[tuple[int, int], ...] = ()
    cache_symbol_source: str | None = None
    cache_hgnc_id: str | None = None

    @property
    def reverse(self):
        return self.strand == "-"

    @property
    def biotype(self):
        return self.metadata.get("transcript_type", self.metadata.get("transcript_biotype", ""))

    @cached_property
    def bounds(self):
        return (self.exons[-1][0], self.exons[0][1]) if self.reverse else (self.exons[0][0], self.exons[-1][1])

    @cached_property
    def _exon_offsets(self):
        rows = []
        offset = 0
        for start, stop in self.exons:
            rows.append((start, stop, offset))
            offset += stop - start
        if self.reverse:
            rows.reverse()
        if any(left[1] > right[0] for left, right in zip(rows, rows[1:])):
            return None
        return rows, [start for start, _, _ in rows]

    def offset(self, position: int) -> int | None:
        if self._exon_offsets is not None:
            rows, starts = self._exon_offsets
            index = bisect_right(starts, position) - 1
            if index < 0:
                return None
            start, stop, offset = rows[index]
            if position >= stop:
                return None
            return offset + (stop - position - 1 if self.reverse else position - start)
        offset = 0
        for start, stop in self.exons:
            if start <= position < stop:
                return offset + (stop - position - 1 if self.reverse else position - start)
            offset += stop - start
        return None

    @cached_property
    def _introns(self):
        rows = []
        for number, (left, right) in enumerate(zip(self.exons, self.exons[1:]), 1):
            start, stop = (right[1], left[0]) if self.reverse else (left[1], right[0])
            if start < stop:
                rows.append((number, start, stop))
        if self.reverse:
            rows.reverse()
        return rows, [start - 3 for _, start, _ in rows], [stop + 3 for _, _, stop in rows]

    def nearby_introns(self, start, end):
        rows, starts, stops = self._introns
        first = bisect_right(stops, start)
        last = bisect_right(starts, end - 1)
        overlapping = rows[first:last]
        return reversed(overlapping) if self.reverse else overlapping

    @cached_property
    def has_frameshift_intron(self):
        rows, _, _ = self._introns
        return any(stop - start <= 13 for _, start, stop in rows)

    @cached_property
    def coding_bounds(self) -> tuple[int, int] | None:
        if not self.cds:
            return None
        coding = [(start, end) for start, end, _ in self.cds] + self.stops
        offsets = [self.offset(position) for start, end in coding for position in (start, end - 1)]
        if any(position is None for position in offsets):
            return None
        first_phase = self.cds[0][2]
        return min(offsets) + first_phase, max(offsets) + 1

    def orient(self, sequence: str) -> str:
        return sequence.translate(COMPLEMENT)[::-1] if self.reverse else sequence


def _core_chrom(name: str) -> str:
    name = name.removeprefix("chr")
    return "MT" if name == "M" else name


class TranscriptIndex:
    def __init__(self, transcripts):
        groups = defaultdict(list)
        for model in transcripts:
            if model.exons:
                groups[_core_chrom(model.chrom)].append(model)
        self.chromosomes = {}
        for chrom, models in groups.items():
            items = sorted(models, key=lambda model: (model.bounds[0], model.bounds[1], model.name))
            self.chromosomes[chrom] = (items, [model.bounds[0] for model in items],
                                       list(accumulate((model.bounds[1] for model in items), max)))

    def nearby(self, chrom: str, start: int, end: int, distance: int = 5000):
        if _core_chrom(chrom) not in self.chromosomes:
            return
        items, starts, ends = self.chromosomes[_core_chrom(chrom)]
        lower = start - distance
        first = bisect_right(ends, lower)
        last = bisect_right(starts, end + distance - 1)
        for model in items[first:last]:
            if model.bounds[1] > lower:
                yield model


def _table_intervals(source):
    """Conservative bounds for sequence alleles including insertions at either edge."""
    spans = defaultdict(list)
    with _read_vcf(source) as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            chrom, position, _, ref, alts, *_ = line.split("\t", 5)
            if not re.fullmatch("[ACGTNacgtn]+", ref) or not re.fullmatch("[ACGTNacgtn,.*]+", alts):
                return None
            start = int(position) - 1
            spans[_core_chrom(chrom)].append((start - 5001, start + len(ref) + 5001))
    return {chrom: ([a for a, _ in rows], list(accumulate((b for _, b in rows), max)))
            for chrom, items in spans.items() for rows in [sorted(items)]}


def transcript_models(gtf: Path, *, intervals=None) -> dict[str, TranscriptModel]:
    transcripts = {}
    previous_prefix, previous_model = "", None
    skipped = set()
    skip_bounds = None
    opener = gzip_open if gtf.suffix in {".gz", ".bgz"} else open
    with opener(gtf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#") or line.isspace():
                continue
            chrom, _, feature, first, last, _, strand, phase, raw = line.split("\t", 8)
            if feature not in {"transcript", "exon", "CDS", "stop_codon"} or strand not in {"+", "-"}:
                continue
            if intervals is not None:
                # Read every feature. Only skip construction of models that a
                # canonical transcript span proves cannot reach any VCF edit.
                # Non-contiguous or inconsistent annotations use the full parser.
                if feature == "transcript":
                    skip_bounds = None
                    prefix = _GTF_GENE_TRANSCRIPT_PREFIX.match(raw)
                    if prefix is None or prefix[1] in skipped or prefix[1] in transcripts:
                        return transcript_models(gtf)
                    left, right = int(first) - 1, int(last)
                    starts, ends = intervals.get(_core_chrom(chrom), ((), ()))
                    index = bisect_right(starts, right)
                    if not index or ends[index - 1] < left:
                        skipped.add(prefix[1])
                        skip_bounds = (chrom, strand, left, right, prefix[0])
                        continue
                elif skip_bounds:
                    contig, direction, left, right, prefix = skip_bounds
                    if (chrom != contig or strand != direction or not raw.startswith(prefix)
                            or not left <= int(first) - 1 < int(last) <= right):
                        return transcript_models(gtf)
                    if feature == "CDS" and phase != ".":
                        int(phase)
                    continue
                elif previous_model is None or not raw.startswith(previous_prefix):
                    return transcript_models(gtf)
            # Adjacent features often have an identical, canonical gene/transcript prefix.
            attributes = None
            if previous_model is not None and raw.startswith(previous_prefix):
                model = previous_model
            else:
                canonical = _GTF_GENE_TRANSCRIPT_PREFIX.match(raw)
                identifier = canonical or TRANSCRIPT_ID.search(raw)
                if identifier is None:
                    continue
                name = identifier[1]
                model = transcripts.get(name)
                if model is None:
                    attributes = GTF_ATTRIBUTE.findall(raw)
                    model = transcripts[name] = TranscriptModel(chrom, strand, name, dict(attributes))
                if canonical is not None:
                    previous_prefix, previous_model = canonical[0], model
            if feature == "transcript":
                if attributes is None:
                    attributes = GTF_ATTRIBUTE.findall(raw)
                model.metadata.update(attributes)
                model.tags.update(value for key, value in attributes if key == "tag")
            else:
                span = (int(first) - 1, int(last))
                if feature == "exon":
                    model.exons.append(span)
                elif feature == "CDS":
                    model.cds.append((*span, int(phase) if phase != "." else 0))
                else:
                    model.stops.append(span)
    for model in transcripts.values():
        model.exons = sorted(set(model.exons), reverse=model.reverse)
        model.cds = sorted(set(model.cds), reverse=model.reverse)
    return transcripts


@dataclass(frozen=True)
class Edit:
    start: int
    ref: str
    alt: str
    splice_span: tuple[int, int] | None = None
    allow_hgvs_duplication: bool = True
    record_edit: tuple[int, str, str] | None = None

    @property
    def end(self):
        return self.start + len(self.ref)

    @property
    def affected(self):
        return (self.start, self.end) if self.ref else (max(0, self.start - 1), self.start + 1)


def minimal_edit(position: int, reference: str, alternate: str) -> Edit:
    start = position - 1
    while reference and alternate and reference[0] == alternate[0]:
        reference, alternate = reference[1:], alternate[1:]
        start += 1
    while reference and alternate and reference[-1] == alternate[-1]:
        reference, alternate = reference[:-1], alternate[:-1]
    return Edit(start, reference, alternate)


def _overlaps(start, end, left, right):
    return start < right and end > left


def _splice_terms(model: TranscriptModel, start: int, end: int, *,
                  insertion: bool = False) -> tuple[set[str], str, bool]:
    terms = set()
    introns = []
    frameshift_gap = False
    total = len(model.exons) - 1
    for i, first, last in model.nearby_introns(start, end):
        # Express the intron as offsets from the donor in transcript direction.
        lo, hi = (last - end, last - start) if model.reverse else (start - first, end - first)
        size = last - first

        def overlaps_site(left, right):
            # VEP represents insertions as a gap. Both flanks must be inside a site.
            return left <= lo and hi <= right if insertion else _overlaps(lo, hi, left, right)

        inside = _overlaps(lo, hi, 0, size)
        if inside:
            introns.append(str(i))
        # VEP treats introns with at most 13 bases as gaps in the coding
        # alignment. Their boundary windows can extend into the opposite exon.
        if size <= 13:
            if overlaps_site(0, size):
                frameshift_gap = True
                continue
            if _overlaps(lo, hi, -3, size + 3):
                if overlaps_site(0, 2):
                    terms.add("splice_donor_variant")
                if overlaps_site(size - 2, size):
                    terms.add("splice_acceptor_variant")
                if overlaps_site(4, 5):
                    terms.add("splice_donor_5th_base_variant")
                elif overlaps_site(2, 6):
                    terms.add("splice_donor_region_variant")
                if overlaps_site(size - 17, size - 2):
                    terms.add("splice_polypyrimidine_tract_variant")
                terms.add("splice_region_variant")
            continue
        if inside:
            if overlaps_site(0, min(size, 2)):
                terms.add("splice_donor_variant")
            if overlaps_site(4, min(size, 5)):
                terms.add("splice_donor_5th_base_variant")
            elif overlaps_site(2, min(size, 6)):
                terms.add("splice_donor_region_variant")
            if overlaps_site(max(0, size - 2), size):
                terms.add("splice_acceptor_variant")
            if _overlaps(lo, hi, max(0, size - 17), max(0, size - 2)):
                terms.add("splice_polypyrimidine_tract_variant")
            if not insertion and overlaps_site(2, size - 2):
                terms.add("intron_variant")
        if (overlaps_site(-3, 0) or overlaps_site(size, size + 3)
                or overlaps_site(2, min(size, 8))
                or overlaps_site(max(0, size - 8), max(0, size - 2))
                or insertion and lo + 1 in (0, 2, size - 2, size)):
            terms.add("splice_region_variant")
    if terms.intersection({"splice_donor_variant", "splice_acceptor_variant",
                           "splice_donor_region_variant", "splice_donor_5th_base_variant"}):
        terms.discard("splice_region_variant")
    if "splice_polypyrimidine_tract_variant" in terms and model.has_frameshift_intron:
        # The Ensembl exon predicate expands exons by 12 bases when the
        # transcript has a frameshift intron. It masks the intronic tract term.
        if any(_overlaps(start, end, left - 12, right + 12) for left, right in model.exons):
            terms.discard("splice_polypyrimidine_tract_variant")
    if not introns:
        return terms, "", frameshift_gap
    span = introns[0] if len(introns) == 1 else f"{introns[0]}-{introns[-1]}"
    return terms, f"{span}/{total}", frameshift_gap


def _transcript_offsets(model: TranscriptModel, edit: Edit) -> tuple[int, int] | None:
    if edit.ref:
        positions = [model.offset(position) for position in range(edit.start, edit.end)]
        if None in positions or not positions:
            return None
        begin, end = min(positions), max(positions) + 1
        return (begin, end) if end - begin == len(positions) else None
    before, after = model.offset(edit.start - 1), model.offset(edit.start)
    if before is not None and after is not None and abs(before - after) == 1:
        insertion = max(before, after)
        return insertion, insertion
    return None


def _positions(start: int, stop: int) -> str:
    if start == stop:
        return f"{start}-{start + 1}"
    return str(stop) if start + 1 == stop else f"{start + 1}-{stop}"


def _partial_coding_positions(model, coding, first, last):
    """Report mapped endpoint coordinates for an edit spanning a CDS boundary."""
    start, stop = coding
    phase_padding = 3 if model.cds[0][2] else 0
    endpoints = [base - start + phase_padding if base is not None and start <= base < stop else None
                 for base in (first, last)]
    if all(base is None for base in endpoints):
        return {}
    return {
        "CDS_position": "-".join("?" if base is None else str(base + 1) for base in endpoints),
        "Protein_position": "-".join("?" if base is None else str(base // 3 + 1) for base in endpoints),
    }


def _hgvs_location(coding: tuple[int, int] | None, offset: int) -> str:
    if coding is None:
        return str(offset + 1)
    lo, hi = coding
    if offset < lo:
        return str(offset - lo)
    if offset >= hi:
        return f"*{offset - hi + 1}"
    return str(offset - lo + 1)


def _hgvs_exonic_coding(model: TranscriptModel, coding, offset: int, *, snp: bool):
    if coding is None or not (phase := model.cds[0][2]):
        return coding
    start, end = coding
    annotated_start = start - phase
    # The coding SNP path uses the padded CDS coordinate, whereas indels use the
    # annotated cDNA origin.
    if snp and annotated_start <= offset < end:
        annotated_start -= 3 - phase
    return annotated_start, end


def _intronic_location(model: TranscriptModel, coding, position: int) -> str | None:
    """Return an HGVS intron coordinate for a zero-based genomic base."""
    # Intronic HGVS uses the annotated coding start, before the first CDS phase is removed.
    if coding is not None:
        coding = coding[0] - model.cds[0][2], coding[1]

    def anchored(offset, distance):
        if coding is not None and offset == coding[1] - 1:
            return f"*{distance}"
        return f"{_hgvs_location(coding, offset)}{distance:+d}"

    for previous, following in zip(model.exons, model.exons[1:]):
        if model.reverse:
            intron_start, intron_end = following[1], previous[0]
            if not intron_start <= position < intron_end:
                continue
            donor_distance = previous[0] - position
            acceptor_distance = position - following[1] + 1
            donor_offset = model.offset(previous[0])
            acceptor_offset = model.offset(following[1] - 1)
        else:
            intron_start, intron_end = previous[1], following[0]
            if not intron_start <= position < intron_end:
                continue
            donor_distance = position - previous[1] + 1
            acceptor_distance = following[0] - position
            donor_offset = model.offset(previous[1] - 1)
            acceptor_offset = model.offset(following[0])
        if donor_offset is None or acceptor_offset is None:
            return None
        if donor_distance <= acceptor_distance:
            return anchored(donor_offset, donor_distance)
        return anchored(acceptor_offset, -acceptor_distance)
    return None


@lru_cache(maxsize=2048)
def _reference_translation(cds: str, mitochondrial: bool) -> str:
    return translate(cds, mitochondrial=mitochondrial)


def _coding_change(model: TranscriptModel, cdna: str, coding: tuple[int, int], offsets, edit: Edit):
    start, stop = offsets
    coding_start, coding_end = coding
    boundary_start, boundary_end = start - coding_start, stop - coding_start
    cds = cdna[coding_start:coding_end]
    inserted = model.orient(edit.alt)
    changed = cds[:boundary_start] + inserted + cds[boundary_end:]
    mito = _core_chrom(model.chrom) == "MT"
    length_change = len(inserted) - len(edit.ref)
    codon_start = boundary_start // 3
    window_start = codon_start * 3
    window_stop = max(window_start + 3, ((boundary_end + 2) // 3) * 3)
    alt_stop = max(window_start, window_stop + length_change)
    wt = _reference_translation(cds, mito)
    unchanged_prefix = wt[:codon_start]
    if length_change % 3:
        alt = unchanged_prefix + translate(changed[window_start:], mitochondrial=mito)
    else:
        alt = (unchanged_prefix + translate(changed[window_start:alt_stop], mitochondrial=mito)
               + wt[window_stop // 3:])
    original_stop, first_alt_stop = wt.find("*"), alt.find("*")
    old_codon = cds[window_start:window_stop]
    new_codon = changed[window_start:alt_stop]
    old_aa = wt[codon_start:window_stop // 3]
    new_aa = alt[codon_start:alt_stop // 3]
    stop_loss_position = original_stop
    complete_start = codon_start == 0 and not model.cds[0][2] and "cds_start_NF" not in model.tags
    restored_start = complete_start and not length_change and cds[:3] != "ATG" and changed[:3] == "ATG"
    terminal_stop_retained = (
        not edit.ref and length_change % 3 and old_aa == new_aa == "*" and window_stop == len(cds)
    )
    insertion_retains_residue = (
        not edit.ref and boundary_start != window_start and len(old_aa) == 1
        and old_aa != "*" and new_aa.startswith(old_aa) and "*" in new_aa
    )
    retained_stop_insert = new_aa[1:new_aa.index("*") + 1] if insertion_retains_residue else ""
    if terminal_stop_retained or insertion_retains_residue:
        term = "inframe_insertion"
    elif length_change % 3:
        term = "frameshift_variant"
    elif restored_start or codon_start == 0 and wt.startswith("M") and not alt.startswith("M"):
        term = "start_lost"
    elif not length_change and "*" in new_aa and "*" not in old_aa:
        term = "stop_gained"
    elif not length_change and "*" in old_aa and "*" not in new_aa:
        term = "stop_lost"
        stop_loss_position = codon_start + old_aa.index("*")
    elif (length_change and first_alt_stop >= codon_start
          and (original_stop == -1 or first_alt_stop < original_stop + length_change // 3)):
        term = "stop_gained"
    elif (length_change and original_stop >= codon_start
          and (first_alt_stop == -1 or first_alt_stop > original_stop + length_change // 3)):
        term = "stop_lost"
    elif length_change:
        term = "inframe_insertion" if length_change > 0 else "inframe_deletion"
    elif wt == alt:
        if "*" in old_aa:
            term = "stop_retained_variant"
        elif codon_start == 0 and wt.startswith("M"):
            term = "start_retained_variant"
        else:
            term = "synonymous_variant"
    else:
        term = "missense_variant"

    additional_terms = set()
    if restored_start:
        additional_terms.add("start_retained_variant")
    if terminal_stop_retained or insertion_retains_residue:
        additional_terms.add("stop_retained_variant")
    if term == "frameshift_variant":
        if complete_start and cds.startswith("ATG"):
            additional_terms.add("start_retained_variant")
            if not changed.startswith("ATG"):
                additional_terms.add("start_lost")
        # A codon-boundary insertion contributes only its own peptide.
        reference_peptide, alternate_peptide = (
            ("", translate(inserted, mitochondrial=mito))
            if boundary_start == boundary_end == window_start else (old_aa, new_aa)
        )
        if "*" in reference_peptide and "*" not in alternate_peptide:
            additional_terms.add("stop_lost")
        elif "*" in alternate_peptide and "*" not in reference_peptide:
            additional_terms.add("stop_gained")
    partial_terminal = (
        "cds_end_NF" in model.tags and len(cds) % 3 != 0 and window_start == len(cds) // 3 * 3
        and not length_change
    )
    if partial_terminal:
        term = "incomplete_terminal_codon_variant"
        additional_terms.add("coding_sequence_variant")
    inframe_change = term in {"inframe_insertion", "inframe_deletion"}
    if term == "inframe_insertion" and old_aa:
        before_stop, stop, _ = new_aa.partition("*")
        before_stop += stop
        if not (before_stop.startswith(old_aa) or before_stop.endswith(old_aa)):
            term = "protein_altering_variant"
    partial_start = int(bool(model.cds[0][2]))
    # CSQ describes the codons at the input edit. HGVSp below can first
    # trim equal peptides to describe the change in the full translation.
    if boundary_start == boundary_end == window_start:
        window_stop = window_start
        old_codon, new_codon = "", inserted
    protein = _positions(codon_start + partial_start, window_stop // 3 + partial_start)
    left = boundary_start - window_start

    def display_codon(codon, allele_length):
        return (codon[:left].lower() + codon[left:left + allele_length].upper()
                + codon[left + allele_length:].lower()) or "-"

    def display_peptide(codon):
        peptide = translate(codon, mitochondrial=mito)
        if len(codon) % 3 and peptide != "*":
            peptide += "X"
        return peptide or "-"

    ref_peptide, alt_peptide = map(display_peptide, (old_codon, new_codon))
    result = {"CDS_position": _positions(boundary_start + partial_start * 3, boundary_end + partial_start * 3),
              "Protein_position": protein,
              "Codons": f"{display_codon(old_codon, len(edit.ref))}/{display_codon(new_codon, len(inserted))}",
              "Amino_acids": ref_peptide if ref_peptide == alt_peptide else f"{ref_peptide}/{alt_peptide}"}
    protein_change_start = None
    if inframe_change:
        first = codon_start
        while first < min(len(wt), len(alt)) and wt[first] == alt[first]:
            first += 1
        common_end = 0
        while (common_end < min(len(wt), len(alt)) - first
               and wt[-1 - common_end] == alt[-1 - common_end]):
            common_end += 1
        old_aa = wt[first:len(wt) - common_end]
        new_aa = alt[first:len(alt) - common_end]
        protein_change_start = first
    protein_id = model.metadata.get("protein_id")
    if protein_id and not terminal_stop_retained:
        if partial_terminal:
            result["HGVSp"] = f"{protein_id}:p.Ter{codon_start + 1 + partial_start}="
        elif term == "start_lost":
            result["HGVSp"] = f"{protein_id}:p.{AA3.get(wt[0], 'Xaa')}1?"
        elif (term == "stop_gained" and not edit.ref and 0 < first_alt_stop < len(wt)
              and wt[first_alt_stop] != "*" and wt[:first_alt_stop] == alt[:first_alt_stop]):
            left, right = wt[first_alt_stop - 1:first_alt_stop + 1]
            result["HGVSp"] = (f"{protein_id}:p.{AA3.get(left, 'Xaa')}{first_alt_stop + partial_start}_"
                               f"{AA3.get(right, 'Xaa')}{first_alt_stop + 1 + partial_start}insTer")
        elif insertion_retains_residue and codon_start + 1 < len(wt):
            left, right = wt[codon_start:codon_start + 2]
            inserted_names = "".join(AA3.get(amino_acid, "Xaa") for amino_acid in retained_stop_insert)
            result["HGVSp"] = (f"{protein_id}:p.{AA3.get(left, 'Xaa')}{codon_start + 1 + partial_start}_"
                               f"{AA3.get(right, 'Xaa')}{codon_start + 2 + partial_start}ins{inserted_names}")
        elif term == "stop_lost" and 0 <= stop_loss_position < len(alt):
            extended = unchanged_prefix + translate(changed[window_start:] + cdna[coding_end:], mitochondrial=mito)
            distance = extended.find("*") - len(wt.removesuffix("*"))
            result["HGVSp"] = (f"{protein_id}:p.Ter{stop_loss_position + 1 + partial_start}"
                               f"{AA3.get(alt[stop_loss_position], 'Xaa')}extTer{distance if distance > 0 else '?'}")
        elif term == "frameshift_variant" and codon_start < len(wt):
            extended = unchanged_prefix + translate(changed[window_start:] + cdna[coding_end:], mitochondrial=mito)
            first_change = codon_start
            while first_change < min(len(wt), len(extended)) and wt[first_change] == extended[first_change]:
                first_change += 1
            if first_change < len(wt) and first_change < len(extended):
                old_name = AA3.get(wt[first_change], "Xaa")
                changed_aa = extended[first_change]
                prefix = f"{protein_id}:p.{old_name}{first_change + 1 + partial_start}"
                if first_change == 0 and wt.startswith("M") and not partial_start:
                    result["HGVSp"] = prefix + "?"
                elif changed_aa == "*":
                    result["HGVSp"] = prefix + "Ter"
                else:
                    next_stop = extended.find("*", first_change + 1)
                    distance = next_stop - first_change + 1 if next_stop >= 0 else "?"
                    result["HGVSp"] = f"{prefix}{AA3.get(changed_aa, 'Xaa')}fsTer{distance}"
        elif wt == alt and codon_start < len(wt):
            result["HGVSp"] = f"{protein_id}:p.{AA3.get(wt[codon_start], 'Xaa')}{codon_start + 1 + partial_start}="
        elif len(wt) == len(alt):
            changed_positions = [index for index, pair in enumerate(zip(wt, alt, strict=True))
                                 if pair[0] != pair[1]]
            if len(changed_positions) == 1:
                position = changed_positions[0]
                result["HGVSp"] = (f"{protein_id}:p.{AA3.get(wt[position], 'Xaa')}{position + 1 + partial_start}"
                                   f"{AA3.get(alt[position], 'Xaa')}")
        elif inframe_change and protein_change_start is not None:
            first = protein_change_start
            aa_names = lambda sequence: "".join(AA3.get(amino_acid, "Xaa") for amino_acid in sequence)
            if old_aa and not new_aa:
                if len(old_aa) == 1:
                    # A post-deletion search starting at the final translated
                    # residue has no downstream peptide in the VEP mapper.
                    if (first and first == window_stop // 3 == len(wt.removesuffix("*")) - 1
                            and wt[first - 1] == wt[first]):
                        first -= 1
                    change = f"{AA3.get(old_aa, 'Xaa')}{first + 1 + partial_start}del"
                else:
                    change = (f"{AA3.get(old_aa[0], 'Xaa')}{first + 1 + partial_start}_"
                              f"{AA3.get(old_aa[-1], 'Xaa')}{first + len(old_aa) + partial_start}del")
                result["HGVSp"] = f"{protein_id}:p.{change}"
            elif new_aa and not old_aa:
                duplicated_start = None
                if first >= len(new_aa) and wt[first - len(new_aa):first] == new_aa:
                    duplicated_start = first - len(new_aa)
                elif wt[first:first + len(new_aa)] == new_aa:
                    duplicated_start = first
                if duplicated_start is not None:
                    if len(new_aa) == 1:
                        change = f"{AA3.get(new_aa, 'Xaa')}{duplicated_start + 1 + partial_start}dup"
                    else:
                        change = (f"{AA3.get(new_aa[0], 'Xaa')}{duplicated_start + 1 + partial_start}_"
                                  f"{AA3.get(new_aa[-1], 'Xaa')}{duplicated_start + len(new_aa) + partial_start}dup")
                elif 0 < first < len(wt):
                    change = (f"{AA3.get(wt[first - 1], 'Xaa')}{first + partial_start}_"
                              f"{AA3.get(wt[first], 'Xaa')}{first + 1 + partial_start}ins{aa_names(new_aa)}")
                else:
                    change = ""
                if change:
                    result["HGVSp"] = f"{protein_id}:p.{change}"
            elif old_aa and new_aa:
                if len(old_aa) == 1:
                    span = f"{AA3.get(old_aa, 'Xaa')}{first + 1 + partial_start}"
                else:
                    span = (f"{AA3.get(old_aa[0], 'Xaa')}{first + 1 + partial_start}_"
                            f"{AA3.get(old_aa[-1], 'Xaa')}{first + len(old_aa) + partial_start}")
                result["HGVSp"] = f"{protein_id}:p.{span}delins{aa_names(new_aa)}"
    if term == "frameshift_variant":
        # The plugin translates Ensembl's padded CDS on incomplete starts.
        padded = ("NNN" if partial_start else "") + changed
        result["FrameshiftSequence"] = translate(padded + cdna[coding_end:], to_stop=True, mitochondrial=mito)
    return additional_terms | {term}, result, wt.removesuffix("*")


def _c_hgvs(model: TranscriptModel, coding, offsets, edit: Edit) -> str:
    start, stop = offsets
    reference, alternate = model.orient(edit.ref), model.orient(edit.alt)
    snp = len(reference) == len(alternate) == 1

    def location(offset):
        return _hgvs_location(_hgvs_exonic_coding(model, coding, offset, snp=snp), offset)

    if start == stop:
        change = f"{location(start - 1)}_{location(start)}ins{alternate}"
    elif snp:
        change = f"{location(start)}{reference}>{alternate}"
    else:
        span = location(start) if stop == start + 1 else f"{location(start)}_{location(stop - 1)}"
        change = span + (f"delins{alternate}" if alternate else "del")
    return f"{model.name}:{'c' if coding else 'n'}.{change}"


def _intronic_hgvs(model: TranscriptModel, coding, edit: Edit) -> str | None:
    positions = range(edit.start, edit.end) if edit.ref else ()
    locations = [_intronic_location(model, coding, position) for position in positions]
    if not locations or any(location is None for location in locations):
        return None
    if model.reverse:
        locations.reverse()
    reference, alternate = model.orient(edit.ref), model.orient(edit.alt)
    if len(reference) == len(alternate) == 1:
        change = f"{locations[0]}{reference}>{alternate}"
    else:
        span = locations[0] if len(locations) == 1 else f"{locations[0]}_{locations[-1]}"
        change = span + (f"delins{alternate}" if alternate else "del")
    return f"{model.name}:{'c' if coding else 'n'}.{change}"


def _shift_indel(model: TranscriptModel, edit: Edit, fetch):
    start, end = edit.start, edit.end
    motif = model.orient(edit.ref or edit.alt)
    shift = 0
    cursor = start if model.reverse else end
    limit = max(0, cursor - 1000) if model.reverse else cursor + 1000
    while cursor != limit:
        left, right = ((max(limit, cursor - 128), cursor) if model.reverse else
                       (cursor, min(limit, cursor + 128)))
        bases = model.orient(fetch(left, right))
        matched = 0
        for base in bases:
            if base != motif[(shift + matched) % len(motif)]:
                break
            matched += 1
        shift += matched
        if matched != right - left:
            break
        cursor = left if model.reverse else right
    rotation = shift % len(motif)
    delta = -shift if model.reverse else shift
    return start + delta, end + delta, motif[rotation:] + motif[:rotation], shift


def _hgvs_with_reference(model: TranscriptModel, coding, edit: Edit, fetch, *, shift_indels: bool):
    """Normalize on genomic sequence before projecting onto transcript coordinates."""
    def location(position):
        offset = model.offset(position)
        if offset is None:
            return _intronic_location(model, coding, position)
        snp = len(edit.ref) == len(edit.alt) == 1
        return _hgvs_location(_hgvs_exonic_coding(model, coding, offset, snp=snp), offset)

    def span(first, last):
        positions = (last, first) if model.reverse else (first, last)
        left, right = map(location, positions)
        if left is None or right is None:
            return None
        return left if first == last else f"{left}_{right}"

    start, end = edit.start, edit.end
    lo, hi = model.bounds
    if start < lo or end > hi:
        return None, 0
    reference, alternate = model.orient(edit.ref), model.orient(edit.alt)
    shift = 0
    if shift_indels and bool(reference) != bool(alternate):
        start, end, motif, shift = _shift_indel(model, edit, fetch)
        if alternate:
            alternate = motif

    if (start == end and not lo < start < hi) or (start != end and not lo <= start < end <= hi):
        return None, 0

    if start == end:
        coordinates = span(start - 1, start)
        change = f"ins{alternate}"
        if edit.allow_hgvs_duplication:
            lower, upper = start - len(alternate), start
            upstream, downstream = (upper, lower) if model.reverse else (lower, upper)
            candidates = (upstream,) if shift_indels else (downstream, upstream)
            for dup_start in candidates:
                dup_end = dup_start + len(alternate)
                if (dup_start >= lo and dup_end <= hi
                        and model.orient(fetch(dup_start, dup_end)) == alternate):
                    coordinates = span(dup_start, dup_end - 1)
                    change = "dup"
                    break
    else:
        coordinates = span(start, end - 1)
        if len(reference) == len(alternate) == 1:
            change = f"{reference}>{alternate}"
        else:
            change = f"delins{alternate}" if alternate else "del"
    if coordinates is None:
        return None, 0
    return f"{model.name}:{'c' if coding else 'n'}.{coordinates}{change}", shift


def _transcript_fields(model, allele):
    attrs = model.metadata
    tsl = re.match(r"(\d+)", attrs.get("transcript_support_level", ""))
    result = {
        "Allele": allele, "SYMBOL": (attrs.get("gene_name", "")
                                                   if attrs.get("gene_name") != attrs.get("gene_id", "").partition(".")[0]
                                                   else ""),
        "Gene": attrs.get("gene_id", ""),
        "Feature_type": "Transcript", "Feature": model.name, "BIOTYPE": model.biotype,
        "STRAND": "-1" if model.reverse else "1", "TSL": tsl[1] if tsl else "",
        "HGNC_ID": attrs.get("hgnc_id", ""), "SYMBOL_SOURCE": "HGNC" if attrs.get("hgnc_id") else "",
    }
    if model.cache_hgnc_id is not None:
        result["HGNC_ID"] = model.cache_hgnc_id
    if model.cache_symbol_source is not None:
        result["SYMBOL_SOURCE"] = model.cache_symbol_source
    flags = [flag for flag in ("cds_start_NF", "cds_end_NF") if flag in model.tags]
    if flags:
        result["FLAGS"] = "&".join(flags)
    return result


def consequence(model: TranscriptModel, edit: Edit, sequence, *, include_plugins: bool,
                genomic_fetch=None, shift_indels: bool = True) -> dict[str, str]:
    start, end = edit.affected
    lo, hi = model.bounds
    result = _transcript_fields(model, edit.alt or "-")
    at_transcript_edge = not edit.ref and edit.start in (lo, hi)
    if at_transcript_edge or end <= lo or start >= hi:
        left_of_transcript = edit.start == lo if at_transcript_edge else end <= lo
        upstream = left_of_transcript != model.reverse
        terms = {"upstream_gene_variant" if upstream else "downstream_gene_variant"}
        distance = 0 if at_transcript_edge else lo - end + 1 if end <= lo else start - hi + 1
        if edit.record_edit:
            record_start, record_ref, _ = edit.record_edit
            distance = min(abs(endpoint - boundary)
                           for endpoint in (record_start + 1, record_start + len(record_ref))
                           for boundary in (lo + 1, hi))
        result["DISTANCE"] = str(distance)
    else:
        splice_start, splice_end = edit.splice_span or (start, end)
        terms, intron, short_gap = _splice_terms(model, splice_start, splice_end, insertion=not edit.ref)
        exons = [str(index) for index, (first, last) in enumerate(model.exons, 1)
                 if _overlaps(start, end, first, last)]
        if intron:
            result["INTRON"] = intron
        if exons:
            span = exons[0] if len(exons) == 1 else f"{exons[0]}-{exons[-1]}"
            result["EXON"] = f"{span}/{len(model.exons)}"
        offsets = _transcript_offsets(model, edit)
        junction_insertion = not edit.ref and offsets is None and bool(exons) and bool(intron)
        if junction_insertion:
            previous, following = (model.offset(edit.start - 1), model.offset(edit.start))
            if model.reverse:
                previous, following = following, previous
            boundary = following if following is not None else previous + 1
            offsets = boundary, boundary
            result.pop("EXON")
            result.pop("INTRON")
        coding = model.coding_bounds
        if edit.ref and not edit.alt and start <= lo and end >= hi:
            terms.add("transcript_ablation")
        if offsets is not None:
            a, b = offsets
            result["cDNA_position"] = _positions(a, b)
            result["HGVSc"] = _c_hgvs(model, coding, offsets, edit)
            if coding is None:
                terms.add("non_coding_transcript_variant" if junction_insertion else
                          "non_coding_transcript_exon_variant")
            elif b <= coding[0]:
                terms.add("5_prime_UTR_variant")
            elif a >= coding[1]:
                terms.add("3_prime_UTR_variant")
            elif a >= coding[0] and b <= coding[1]:
                cdna = sequence(model.name)
                coding_terms, fields, wildtype = _coding_change(model, cdna, coding, offsets, edit)
                terms.update(coding_terms)
                result.update(fields)
                # A mixed VCF record can retain its untrimmed reference span
                # for CSQ positions and codons while HGVS uses the minimal allele.
                if edit.record_edit:
                    record_edit = Edit(*edit.record_edit)
                    record_offsets = _transcript_offsets(model, record_edit)
                    if record_offsets and coding[0] <= record_offsets[0] < record_offsets[1] <= coding[1]:
                        _, record_fields, _ = _coding_change(model, cdna, coding, record_offsets, record_edit)
                        result["cDNA_position"] = _positions(*record_offsets)
                        for key in ("CDS_position", "Protein_position", "Amino_acids", "Codons"):
                            result[key] = record_fields[key]
                if include_plugins:
                    result["WildtypeProtein"] = wildtype
                    if any("splice" in term for term in terms):
                        result.pop("FrameshiftSequence", None)
            else:
                if a < coding[0]:
                    terms.add("5_prime_UTR_variant")
                if b > coding[1]:
                    terms.add("3_prime_UTR_variant")
                result.update(_partial_coding_positions(model, coding, a, b - 1))
                if (not edit.alt and coding[1] - 3 <= a < coding[1] < b
                        and "cds_end_NF" not in model.tags):
                    cdna = sequence(model.name)
                    stop = coding[1]
                    edited = cdna[:a] + cdna[b:]
                    mito = _core_chrom(model.chrom) == "MT"
                    if (translate(cdna[stop - 3:stop], mitochondrial=mito) == "*"
                            and translate(edited[stop - 3:stop], mitochondrial=mito) == "*"):
                        terms.add("stop_retained_variant")
                start_deletion = (not edit.alt and a < coding[0] < b <= coding[0] + 3
                                  and not model.cds[0][2] and "cds_start_NF" not in model.tags)
                if start_deletion:
                    terms.update(("start_lost", "start_retained_variant"))
                elif "stop_retained_variant" not in terms:
                    terms.add("coding_sequence_variant")
        elif not exons:
            intronic_hgvs = _intronic_hgvs(model, coding, edit)
            if intronic_hgvs:
                result["HGVSc"] = intronic_hgvs
            if short_gap and coding is not None and (
                min(a for a, _, _ in model.cds) < end and start < max(b for _, b, _ in model.cds)
            ):
                terms.add("coding_sequence_variant")
            elif not terms.intersection({"splice_donor_variant", "splice_acceptor_variant"}):
                terms.add("intron_variant")
            coding_biotypes = {"protein_coding", "nonsense_mediated_decay", "non_stop_decay",
                               "protein_coding_LoF"}
            if coding is None and model.biotype and model.biotype not in coding_biotypes:
                terms.add("non_coding_transcript_variant")
        elif coding is not None:
            first, last = (model.offset(end - 1), model.offset(start)) if model.reverse else (
                model.offset(start), model.offset(end - 1))
            if edit.ref and (first is None) != (last is None):
                result["cDNA_position"] = (f"?-{last + 1}" if first is None else f"{first + 1}-?")
                clipped = [model.offset(position) for left, right in model.exons
                           if _overlaps(start, end, left, right)
                           for position in (max(start, left), min(end, right) - 1)]
                if min(clipped) < coding[0] or (first is None and (end > hi if model.reverse else start < lo)):
                    terms.add("5_prime_UTR_variant")
                if max(clipped) >= coding[1]:
                    terms.add("3_prime_UTR_variant")
                if min(clipped) < coding[1] and max(clipped) >= coding[0]:
                    terms.add("coding_sequence_variant")
                    result.update(_partial_coding_positions(model, coding, first, last))
            else:
                terms.add("coding_sequence_variant")
        elif "transcript_ablation" not in terms:
            terms.add("non_coding_transcript_exon_variant")
            first, last = (model.offset(end - 1), model.offset(start)) if model.reverse else (
                model.offset(start), model.offset(end - 1))
            if edit.ref and (first is None) != (last is None):
                result["cDNA_position"] = (f"?-{last + 1}" if first is None else f"{first + 1}-?")
        if model.biotype == "nonsense_mediated_decay":
            terms.add("NMD_transcript_variant")
        if any(_overlaps(start, end, left, right) for left, right in model.mature_mirna):
            terms.difference_update(("non_coding_transcript_variant", "non_coding_transcript_exon_variant"))
            terms.add("mature_miRNA_variant")
        if genomic_fetch is not None and (len(edit.ref) != len(edit.alt) or offsets is None):
            hgvs, shift = _hgvs_with_reference(model, coding, edit, genomic_fetch, shift_indels=shift_indels)
            if hgvs:
                result["HGVSc"] = hgvs
                if shift:
                    result["HGVS_OFFSET"] = str(shift)
                    delta = -shift if model.reverse else shift
                    if "HGVSp" in result:
                        if model.offset(start + delta) is None and model.offset(end - 1 + delta) is None:
                            result.pop("HGVSp")
                            if edit.ref and not edit.alt and "frameshift_variant" in terms:
                                _, _, shifted_gap = _splice_terms(model, start + delta, end + delta)
                                if shifted_gap:
                                    terms.add("splice_region_variant")
                                    result.pop("FrameshiftSequence", None)
                    elif short_gap and coding is not None and edit.ref and not edit.alt:
                        shifted = Edit(edit.start + delta, genomic_fetch(edit.start + delta, edit.end + delta), "")
                        shifted_offsets = _transcript_offsets(model, shifted)
                        if shifted_offsets and coding[0] <= shifted_offsets[0] < shifted_offsets[1] <= coding[1]:
                            _, shifted_fields, _ = _coding_change(model, sequence(model.name), coding,
                                                                 shifted_offsets, shifted)
                            if "HGVSp" in shifted_fields:
                                result["HGVSp"] = shifted_fields["HGVSp"]
            else:
                result.pop("HGVSc", None)
                crosses_start = start < lo < end if not model.reverse else start < hi < end
                if (crosses_start and shift_indels and coding and edit.ref and not edit.alt
                        and len(edit.ref) % 3 == 0 and not model.cds[0][2]
                        and (protein_id := model.metadata.get("protein_id"))):
                    shifted_start, shifted_end, _, shift = _shift_indel(model, edit, genomic_fetch)
                    shifted = Edit(shifted_start, genomic_fetch(shifted_start, shifted_end), "")
                    fitted = _transcript_offsets(model, shifted)
                    if shift and fitted and fitted[0] == coding[0] and fitted[1] <= coding[1]:
                        deleted = translate(sequence(model.name)[fitted[0]:fitted[1]],
                                            mitochondrial=_core_chrom(model.chrom) == "MT")
                        if deleted and "*" not in deleted:
                            first, last = AA3.get(deleted[0], "Xaa"), AA3.get(deleted[-1], "Xaa")
                            span = f"{first}1_{last}{len(deleted)}" if len(deleted) > 1 else f"{first}1"
                            result["HGVS_OFFSET"] = str(shift)
                            result["HGVSp"] = f"{protein_id}:p.{span}del"
    ordered = sorted(terms, key=RANK.__getitem__)
    result["Consequence"] = "&".join(ordered)
    result["IMPACT"] = IMPACT[ordered[0]]
    if include_plugins and "WildtypeProtein" not in result and (coding := model.coding_bounds):
        cdna = sequence(model.name)
        result["WildtypeProtein"] = _reference_translation(
            cdna[coding[0]:coding[1]], _core_chrom(model.chrom) == "MT"
        ).removesuffix("*")
    return result


def _structural_type(allele):
    if allele.startswith("<") and allele.endswith(">"):
        return allele[1:-1].split(":", 1)[0].upper()
    if "[" in allele or "]" in allele or (len(allele) > 1 and (allele.startswith(".") or allele.endswith("."))):
        return "BND"
    return None


def _structural_span(kind, position, info, allele_index):
    if kind in {"BND", "TRA"}:
        return position - 1, position
    if kind in {"INS", "MEI"}:
        return position, position + 1
    end = info.get("END", "").split(",")[0]
    if end.isdigit() and int(end) > position:
        return position, int(end)
    sizes = info.get("SVLEN", "").split(",")
    length = sizes[min(allele_index, len(sizes) - 1)]
    if length.lstrip("+-").isdigit():
        return position, position + max(1, abs(int(length)))
    return position, position + 1


def _structural_consequence(model, kind, allele, start, end):
    result = _transcript_fields(model, allele)
    low, high = model.bounds
    if end <= low or start >= high:
        upstream = (end <= low) != model.reverse
        terms = {"upstream_gene_variant" if upstream else "downstream_gene_variant"}
        result["DISTANCE"] = str(low - end + 1 if end <= low else start - high + 1)
    else:
        terms = set()
        covered = start <= low and high <= end
        exons = [(index, left, right) for index, (left, right) in enumerate(model.exons, 1)
                 if _overlaps(start, end, left, right)]
        if exons:
            first, last = exons[0][0], exons[-1][0]
            result["EXON"] = f"{first if first == last else f'{first}-{last}'}/{len(model.exons)}"
        if covered and kind == "DEL":
            terms.add("transcript_ablation")
        elif covered and kind == "DUP":
            terms.add("transcript_amplification")
        else:
            if kind == "DEL":
                if any(start <= left and right <= end for _, left, right in exons):
                    terms.add("exon_loss_variant")
                if exons and not terms:
                    terms.add("feature_truncation")
            elif kind == "DUP" and exons:
                terms.add("feature_elongation")
            elif kind in {"INV", "BND", "TRA"} and not covered and exons:
                terms.add("feature_truncation")
            if not covered and kind in {"DEL", "DUP", "INS", "MEI", "BND", "TRA", "INV"}:
                # Classify the two edges without treating a completely
                # spanned intron as a breakpoint at both splice sites.
                edges = ((start, start + 1),) if end == start + 1 else ((start, start + 1), (end - 1, end))
                for left, right in edges:
                    splice_terms, intron, _ = _splice_terms(model, left, right, insertion=kind in {"INS", "MEI"})
                    terms.update(splice_terms)
                    if intron:
                        result.setdefault("INTRON", intron)
            if not terms:
                if not exons:
                    terms.add("intron_variant")
                elif kind in {"INS", "MEI"}:
                    terms.add("coding_sequence_variant" if model.cds else "non_coding_transcript_exon_variant")
                else:
                    terms.add("structural_variant")
    ordered = sorted(terms, key=RANK.__getitem__)
    result["Consequence"], result["IMPACT"] = "&".join(ordered), IMPACT[ordered[0]]
    return result


def _appris_rank(value):
    match = re.fullmatch(r"(principal|alternative)_?(\d+)", value)
    return int(match[2]) + (10 if match[1] == "alternative" else 0) if match else 100


def _pick_key(annotation, model: TranscriptModel | None, cache=None):
    rank = min(RANK[term] for term in annotation["Consequence"].split("&"))
    if model is None:
        return True, True, True, 100, 100, True, True, rank, 0, True, True
    if cache is not None:
        return (cache["mane_select"] != "1", cache["mane_plus_clinical"] != "1",
                cache["canonical"] != "1", _appris_rank(cache["appris"]), int(cache["tsl"] or 100),
                cache["biotype"] != "protein_coding", cache["ccds"] != "1", rank,
                -int(cache["length"]), cache["source"] != "ensembl", cache["source"] != "refseq")
    biotype = model.biotype
    coding = model.coding_bounds
    length = coding[1] - coding[0] if coding else sum(end - start for start, end in model.exons)
    appris = min((_appris_rank(tag.removeprefix("appris_")) for tag in model.tags
                  if tag.startswith("appris_")), default=100)
    return ("MANE_Select" not in model.tags, "MANE_Plus_Clinical" not in model.tags,
            "Ensembl_canonical" not in model.tags, appris, int(annotation.get("TSL", "") or 100),
            biotype != "protein_coding", "ccdsid" not in model.metadata, rank, -length, False, True)


def _can_shift_indels(reference: str, alternatives: list[str]) -> bool:
    """VEP shifts records classified as insertions or deletions as a whole."""
    if len(alternatives) == 1:
        return True
    if "*" in alternatives:
        return False
    alleles = [reference, *alternatives]
    while all(alleles) and len({allele[0] for allele in alleles}) == 1:
        alleles = [allele[1:] for allele in alleles]
    while all(alleles) and len({allele[-1] for allele in alleles}) == 1:
        alleles = [allele[:-1] for allele in alleles]
    ref, *alts = alleles
    return all(alts) if not ref else not any(alts)


def _vcf_anchor_length(reference: str, alternatives: list[str]) -> int:
    is_indel = any(len(alt) != len(reference) for alt in alternatives)
    shared_anchor = all(alt == "*" or alt[:1] == reference[:1] for alt in alternatives)
    return int(is_indel and shared_anchor)


def _vcf_display_alts(reference: str, alternatives: list[str]) -> list[str]:
    """Remove the shared VCF anchor once for the displayed allele of an indel record."""
    if _vcf_anchor_length(reference, alternatives):
        return [alt if alt == "*" else alt[1:] or "-" for alt in alternatives]
    return alternatives


def _annotation_header(fields, reference, has_reference):
    reference_line = "" if has_reference else f"##reference={reference.absolute().as_uri()}\n"
    return (reference_line + '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. Format: '
            + "|".join(fields) + '">\n')


def _annotate_part(source, reference, output, models, cache, pick):
    index = TranscriptIndex(models.values())
    fields = (*CSQ_FIELDS, *PLUGIN_COLUMNS) if pick else CSQ_FIELDS
    with FastaFile(str(reference)) as fasta, _read_vcf(source) as stream, output.open("w", encoding="utf-8") as dest:
        fasta_aliases = {_core_chrom(chrom): chrom for chrom in fasta.references}
        fasta_names = set(fasta.references)

        @lru_cache(maxsize=512)
        def sequence(name):
            model = models[name]
            contig = model.chrom if model.chrom in fasta_names else fasta_aliases[_core_chrom(model.chrom)]
            return "".join(model.orient(fasta.fetch(contig, start, end).upper()) for start, end in model.exons)

        has_reference = False
        for line in stream:
            has_reference |= line.startswith("##reference=")
            if line.startswith("#CHROM\t"):
                dest.write(_annotation_header(fields, reference, has_reference))
            if line.startswith("##INFO=<ID=CSQ,"):
                continue
            if line.startswith("#"):
                dest.write(line)
                continue
            if not line.strip():
                continue
            row = line.rstrip("\r\n").split("\t")
            contig = row[0] if row[0] in fasta_names else fasta_aliases.get(_core_chrom(row[0]))

            @lru_cache(maxsize=512)
            def fetch(first, last):
                return fasta.fetch(contig, first, last).upper()

            matches = []
            reference_allele = row[3].upper()
            raw_alts = row[4].split(",")
            kinds = [_structural_type(alt) for alt in raw_alts]
            alternatives = [alt if kind else alt.upper() for alt, kind in zip(raw_alts, kinds, strict=True)]
            position = int(row[1])
            sequence_alts = [alt for alt, kind in zip(alternatives, kinds, strict=True) if kind is None]
            sequence_displays = iter(_vcf_display_alts(reference_allele, sequence_alts))
            shift_indels = _can_shift_indels(reference_allele, sequence_alts)
            anchor = _vcf_anchor_length(reference_allele, sequence_alts)
            info_fields = dict(entry.split("=", 1) for entry in row[7].split(";") if "=" in entry) if any(kinds) else {}
            for allele_number, (alt, kind) in enumerate(zip(alternatives, kinds, strict=True)):
                if kind in {"NON_REF", "*"}:
                    continue
                if kind is not None:
                    start, end = _structural_span(kind, position, info_fields, allele_number)
                    matched = [(_structural_consequence(model, kind, alt, start, end), model, None)
                               for model in index.nearby(row[0], start, end)]
                    if not pick:
                        matched.sort(key=lambda match: match[1].name)
                    matches.extend(matched or [({"Allele": alt, "Consequence": "intergenic_variant",
                                                 "IMPACT": "MODIFIER"}, None, None)])
                    continue
                display = next(sequence_displays)
                # GATK emits the spanning-deletion allele alongside ordinary sequence alleles.
                # VEP does not create a CSQ entry for it.
                if alt in {"*", "."}:
                    continue
                if not re.fullmatch(r"[ACGTNacgtn]+", alt) or not re.fullmatch(r"[ACGTNacgtn]+", row[3]):
                    raise ValueError(f"Python consequence annotation requires a sequence allele at {row[0]}:{row[1]}")
                edit = minimal_edit(position, reference_allele, alt)
                if len(sequence_alts) > 1:
                    parsed_ref_length = len(reference_allele) - anchor
                    if edit.ref and parsed_ref_length > len(edit.ref) and len(alt) - anchor <= 1:
                        first = position - 1 + anchor
                        edit = replace(edit, splice_span=(first, first + parsed_ref_length))
                    if not shift_indels and not edit.ref and parsed_ref_length:
                        edit = replace(edit, allow_hgvs_duplication=False)
                    if (not shift_indels and not anchor and "*" not in alternatives
                            and (reference_allele != edit.ref or alt != edit.alt)):
                        edit = replace(edit, record_edit=(position - 1, reference_allele, alt))
                start, end = edit.affected
                matched = []
                for model in index.nearby(row[0], start, end):
                    call = consequence(model, edit, sequence, include_plugins=False, shift_indels=shift_indels,
                                       genomic_fetch=fetch if contig is not None else None)
                    call["Allele"] = display
                    matched.append((call, model, edit))
                if not pick:
                    matched.sort(key=lambda match: match[1].name)
                matches.extend(matched or [({"Allele": display, "Consequence": "intergenic_variant",
                                             "IMPACT": "MODIFIER"}, None, edit)])
            if pick and matches:
                annotation, model, edit = min(
                    matches,
                    key=lambda match: (
                        _pick_key(match[0], match[1], cache.get(match[0].get("Feature"))),
                        match[0].get("Feature", ""),
                    ),
                )
                if model is not None and edit is not None:
                    display = annotation["Allele"]
                    annotation = consequence(model, edit, sequence, include_plugins=True, shift_indels=shift_indels,
                                             genomic_fetch=fetch if contig is not None else None)
                    annotation["Allele"] = display
                    cached = cache.get(model.name, {})
                    if "wildtype_protein" in cached:
                        if cached["wildtype_protein"]:
                            annotation["WildtypeProtein"] = cached["wildtype_protein"]
                        else:
                            annotation.pop("WildtypeProtein", None)
                matches = [(annotation, model, edit)]
            info = [entry for entry in row[7].split(";") if entry != "." and not entry.startswith("CSQ=")]
            if matches:
                # VEP emits intronic offsets and substitutions literally in HGVSc.
                encoded = ["|".join(quote(annotation.get(field, ""), safe=":&/._-*+>?" if field == "HGVSc" else ":&/._-*?")
                                    for field in fields) for annotation, _, _ in matches]
                info.append("CSQ=" + ",".join(encoded))
            row[7] = ";".join(info) or "."
            dest.write("\t".join(row) + "\n")


def _annotate_parallel(source, reference, output, models, cache, pick, workers):
    by_contig = defaultdict(dict)
    for name, model in models.items():
        by_contig[_core_chrom(model.chrom)][name] = model
    fields = (*CSQ_FIELDS, *PLUGIN_COLUMNS) if pick else CSQ_FIELDS
    with TemporaryDirectory(dir=output.parent) as directory, _read_vcf(source) as stream:
        scratch = Path(directory)
        report = scratch / "annotated.vcf"
        with report.open("w", encoding="utf-8") as dest:
            first_row = next(stream, "")
            has_reference = False
            while first_row.startswith("#"):
                has_reference |= first_row.startswith("##reference=")
                if first_row.startswith("#CHROM\t"):
                    dest.write(_annotation_header(fields, reference, has_reference))
                if not first_row.startswith("##INFO=<ID=CSQ,"):
                    dest.write(first_row)
                first_row = next(stream, "")

            futures = []
            with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
                records = (line for line in chain((first_row,), stream) if line.strip())
                for chrom, rows in groupby(records, key=lambda line: _core_chrom(line.split("\t", 1)[0])):
                    shard = scratch / f"{len(futures)}.vcf"
                    annotated = shard.with_suffix(".annotated.vcf")
                    with shard.open("w", encoding="utf-8") as part:
                        part.writelines(rows)
                    subset = by_contig[chrom]
                    metadata = {name: cache[name] for name in subset if name in cache}
                    future = pool.submit(_annotate_part, shard, reference, annotated, subset, metadata, pick)
                    futures.append((future, annotated))
                for future, annotated in futures:
                    future.result()
                    with annotated.open(encoding="utf-8") as part:
                        copyfileobj(part, dest)
        report.replace(output)


def _model_from_cache(name, metadata):
    strand = "-" if str(metadata["cache_strand"]) == "-1" else "+"
    exons = sorted(set(metadata["cache_exons"]), reverse=strand == "-")
    start, stop = (str(metadata.get(key) or "") for key in ("cache_cdna_start", "cache_cdna_end"))
    coding = []
    if start.isdigit() and stop.isdigit() and 1 <= int(start) <= int(stop):
        begin, end = int(start) - 1, int(stop)
        offset = consumed = 0
        for left, right in exons:
            width = right - left
            lo, hi = max(0, begin - offset), min(width, end - offset)
            if lo < hi:
                first, last = (right - hi, right - lo) if strand == "-" else (left + lo, left + hi)
                coding.append((first, last, (-consumed) % 3))
                consumed += hi - lo
            offset += width
        if consumed != end - begin:
            return None
    elif metadata.get("biotype") == "protein_coding":
        # A cached coding transcript still needs a CDS start and end to
        # classify coding variants. Use the matching GTF model when present.
        return None
    annotations = {"gene_id": metadata.get("cache_gene_id", ""), "gene_name": metadata.get("cache_gene_name", ""),
                   "transcript_type": metadata.get("biotype", ""), "protein_id": metadata.get("cache_protein_id", ""),
                   "transcript_support_level": metadata.get("tsl", "")}
    return TranscriptModel(metadata["chromosome"], strand, name, annotations, exons=exons, cds=coding)


def annotate_small_variants(source: Path, gtf: Path | None, reference: Path, output: Path, *, pick: bool,
                            pick_cache: Path | None = None, workers: int = 1,
                            protein_fasta: tuple[Path, Path] | None = None, release_metadata=None) -> None:
    """Annotate GTF transcripts, optionally restricted to release-matched cache entries.

    A supplied export must cover the input intervals and their flanking windows.
    """
    if gtf is None and release_metadata is None:
        raise ValueError("VEP annotation requires a GTF or original cache transcript models")
    scoped = (gtf is not None and pick_cache is not None and not pick and protein_fasta is None
              and source.stat().st_size < (1 << 20))
    intervals = _table_intervals(source) if scoped else None
    models = transcript_models(gtf, intervals=intervals) if gtf is not None else {}
    if pick_cache is not None and release_metadata is not None:
        raise ValueError("Use one source of VEP transcript metadata")
    cache = release_metadata if release_metadata is not None else {}
    if pick_cache is not None:
        with pick_cache.open(encoding="utf-8", newline="") as stream:
            reader = DictReader(stream, delimiter="\t")
            if intervals is None:
                cache = {row["transcript"]: row for row in reader}
            else:
                columns = reader.fieldnames or []
                index = columns.index("transcript")
                seen = False
                for fields in reader.reader:
                    if not fields:
                        continue
                    seen = True
                    if len(fields) != len(columns):
                        raise ValueError(f"Invalid cache row in {pick_cache}")
                    if fields[index] in models:
                        cache[fields[index]] = dict(zip(columns, fields))
                if not seen:
                    raise ValueError(f"No transcripts in cache export {pick_cache}")
        if not cache and intervals is None:
            raise ValueError(f"No transcripts in cache export {pick_cache}")
    if pick_cache is not None or release_metadata is not None:
        models = {name: model for name, model in models.items() if name in cache}
        if release_metadata is not None:
            for name, row in release_metadata.items():
                if name not in models and row.get("cache_exons") and (model := _model_from_cache(name, row)) is not None:
                    models[name] = model
        for name, model in models.items():
            row = cache[name]
            model.cache_hgnc_id = row.get("hgnc_id")
            model.cache_symbol_source = row.get("symbol_source")
            if pick_cache is None and row.get("cds_flags"):
                model.tags.update(row["cds_flags"].split(","))
            if row.get("mature_mirna"):
                model.mature_mirna = tuple((int(first), int(last)) for interval in row["mature_mirna"].split(",")
                                           for first, last in [interval.split("-")])
    output.parent.mkdir(parents=True, exist_ok=True)
    if workers > 1:
        _annotate_parallel(source, reference, output, models, cache, pick, workers)
    else:
        _annotate_part(source, reference, output, models, cache, pick)
    if protein_fasta is not None:
        write_annotation_proteins(output, cache, *protein_fasta)
