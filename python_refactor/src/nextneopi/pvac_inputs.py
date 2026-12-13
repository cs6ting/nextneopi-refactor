"""Convert annotated VCF records and phased nearby alleles into pVACseq inputs."""

import csv
from contextlib import ExitStack
from dataclasses import dataclass
from gzip import open as gzip_open
import logging
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.parse import unquote

from pysam import TabixFile


VARIANT_COLUMNS = (
    "chromosome_name", "start", "stop", "reference", "variant", "gene_name", "transcript_name",
    "transcript_support_level", "transcript_length", "biotype", "amino_acid_change", "codon_change",
    "ensembl_gene_id", "hgvsc", "hgvsp", "wildtype_amino_acid_sequence", "frameshift_amino_acid_sequence",
    "fusion_amino_acid_sequence", "variant_type", "protein_position", "transcript_expression", "gene_expression",
    "normal_depth", "normal_vaf", "tdna_depth", "tdna_vaf", "trna_depth", "trna_vaf", "index",
    "protein_length_change", "fusion_read_support", "fusion_expression",
)
PHASED_COLUMNS = ("chromosome_name", "start", "stop", "reference", "variant",
                  "amino_acid_change", "codon_change", "protein_position", "type", "main_somatic_variant")
REQUIRED_CSQ = {"Allele", "Consequence", "TSL", "BIOTYPE", "FrameshiftSequence", "WildtypeProtein"}
SPLICE_VARIANT_COLUMNS = (
    "chromosome_name", "start", "stop", "reference", "variant", "gene_name", "transcript_name",
    "transcript_support_level", "biotype", "amino_acid_change", "codon_change", "ensembl_gene_id", "hgvsc", "hgvsp",
    "variant_type", "protein_position", "transcript_expression", "gene_expression", "normal_depth", "normal_vaf",
    "tdna_depth", "tdna_vaf", "trna_depth", "trna_vaf",
)
CONSEQUENCES = {
    "frameshift_variant": "FS", "missense_variant": "missense",
    "inframe_insertion": "inframe_ins", "inframe_deletion": "inframe_del",
}
HEADER_FORMAT = re.compile(r"^##FORMAT=<ID=([^,]+),Number=([^,]+),Type=([^,]+)")
GT_SPLIT = re.compile(r"[/|]")
FORMAT_DEFAULTS = {"AF": ("A", "Float"), "RAF": ("A", "Float"), "AD": ("R", "Integer"),
                   "RAD": ("R", "Integer"), "DP": ("1", "Integer"), "RDP": ("1", "Integer")}


@dataclass(frozen=True, slots=True)
class AnnotationHeader:
    samples: tuple[str, ...]
    fields: tuple[str, ...]
    formats: dict[str, tuple[str, str]]
    supported_tsl: bool


@dataclass(frozen=True, slots=True)
class Site:
    chromosome: str
    position: int
    reference: str
    alleles: tuple[str, ...]
    filters: str
    annotations: tuple[dict[str, str], ...]
    calls: tuple[dict[str, str], ...]

    @property
    def insertion_only(self):
        return len(self.reference) == 1 and all(len(alt) > 1 and alt.startswith(self.reference) for alt in self.alleles)

    @property
    def stop(self):
        return self.position if self.insertion_only else self.position - 1 + len(self.reference)

    def location_fields(self, alt):
        start = self.position if self.insertion_only or len(self.reference) > len(alt) else self.position - 1
        return dict(chromosome_name=self.chromosome, start=start, stop=self.stop, reference=self.reference, variant=alt)

    def consequence_annotations(self, alt, *, deletion_alias=False):
        def matching(token):
            return [entry for entry in self.annotations if entry["Allele"] == token]
        found = matching(alt)
        if not found and len(alt) != len(self.reference) and alt[:1] == self.reference[:1]:
            found = matching(alt[1:] or "-")
        if not found and deletion_alias and len(self.reference) > len(alt):
            found = matching("deletion")
        return found


def _header(source):
    fields = ()
    formats = {}
    build38 = False
    for line in source:
        if line.startswith("#CHROM"):
            samples = tuple(line.split()[9:])
            if not fields:
                raise ValueError("VCF has no VEP CSQ format")
            return AnnotationHeader(samples, fields, formats, build38)
        if line.startswith("##INFO=<ID=CSQ,"):
            _, marker, tail = line.partition("Format: ")
            if marker:
                fields = tuple(tail.partition('"')[0].rstrip(">\r\n").split("|"))
        elif line.startswith(("##reference=", "##VEP=")):
            build38 |= "GRCh38" in line or "GRCm38" in line
        elif match := HEADER_FORMAT.match(line):
            formats[match[1]] = match[2], match[3]
    raise ValueError("VCF has no #CHROM header")


def _record(raw, header):
    tokens = raw.rstrip("\r\n").split("\t")
    if len(tokens) < 8:
        raise ValueError("VCF is truncated at the end of the file")
    chrom, pos, _, ref, alt, _, filters, info = tokens[:8]
    try:
        position = int(pos)
    except ValueError as exc:
        raise ValueError(f"VCF is truncated in the middle of an entry near string {pos!r}") from exc
    consequence = next((value[4:] for value in info.split(";") if value.startswith("CSQ=")), "")
    annotations = tuple(dict(zip(header.fields, item.split("|"))) for item in consequence.split(",") if item)
    alleles = tuple(value.removeprefix("<").removesuffix(">") for value in alt.split(",") if value != ".")
    if len(tokens) != 9 + len(header.samples):
        raise ValueError("VCF is truncated at the end of the file")
    format_keys = tokens[8].split(":")
    calls = tuple(dict(zip(format_keys, sample.split(":"))) for sample in tokens[9:])
    return Site(chrom, position, ref, alleles, filters, annotations, calls)


def _open_vcf(path):
    return gzip_open(path, "rt", encoding="utf-8") if Path(path).suffix == ".gz" else open(path, encoding="utf-8")


def _genotype(call):
    alleles = GT_SPLIT.split(call.get("GT", "."))
    return tuple(map(int, alleles)) if "." not in alleles else ()


def _typed(call, key, settings):
    token = call.get(key, ".")
    cardinality, kind = settings.get(key, FORMAT_DEFAULTS.get(key, ("1", "String")))
    convert = {"Integer": int, "Float": float}.get(kind, str)
    if cardinality == "1":
        return None if token in {"", "."} else convert(token)
    return [None if term in {"", "."} else convert(term) for term in token.split(",")] if token not in {"", "."} else []


def _coverage(call, alt_index, alt_count, formats, rna=False):
    depth_field, freq_field, alleles_field = ("RDP", "RAF", "RAD") if rna else ("DP", "AF", "AD")
    depth = _typed(call, depth_field, formats)
    frequency = None
    if freq_field in call:
        frequency = _typed(call, freq_field, formats)
        if isinstance(frequency, list):
            frequency = frequency[alt_index] if len(frequency) > alt_index else None
    elif depth:
        alleles = _typed(call, alleles_field, formats)
        if isinstance(alleles, list):
            offset = len(alleles) - alt_count
            alleles = alleles[alt_index + offset] if offset in {0, 1} else None
        if alleles is not None:
            frequency = int(alleles) / int(depth)
    return depth if depth is not None else "NA", frequency if frequency is not None else "NA"


def _expressions(call, tag, names):
    result = "NA"
    for item in call.get(tag, "").split(","):
        name, separator, expression = item.partition("|")
        if separator and name in names:
            result = expression
    return result


def _hgvs(entry, field):
    # An RNA-evidence VCF writer can escape the percent sign in VEP's encoding.
    return unquote(unquote(entry.get(field, "NA")))


def _protein_position(annotation):
    parts = annotation.get("Protein_position", "").split("/", 1)
    lead = parts[-1] if parts[0] == "-" else parts[0]
    return "" if lead == "-" else lead


def _variant_kind(annotation, ref, alt):
    raw = annotation.get("Consequence", "").lower()
    terms = set(raw.split("&" if "&" in raw else "."))
    if terms & {"start_lost", "stop_retained_variant"}:
        return None
    for term, kind in CONSEQUENCES.items():
        if term in terms:
            return kind
    delta = len(alt) - len(ref)
    if "protein_altering_variant" in terms and delta and delta % 3 == 0:
        return "inframe_ins" if delta > 0 else "inframe_del"


def _tabix_records(tabix, chrom, start, stop):
    if chrom not in tabix.contigs or start < 0:
        return ()
    return tabix.fetch(chrom, start, stop)


def _proximal_variants(site, alt, transcript, index, flank, tabix, header, somatic, pass_only):
    matches = []
    main = None
    for line in _tabix_records(tabix, site.chromosome, site.position - 1 - flank, site.stop + flank):
        candidate = _record(line, header)
        if pass_only and candidate.filters not in {".", "PASS"}:
            continue
        for other_alt in candidate.alleles:
            if candidate.position == site.position and len(candidate.reference) == len(site.reference) and other_alt == alt:
                main = candidate
                continue
            by_transcript = [entry for entry in candidate.consequence_annotations(other_alt) if entry["Feature"] == transcript]
            if by_transcript and "missense_variant" in by_transcript[-1]["Consequence"].lower().split("&"):
                matches.append((candidate, other_alt, by_transcript[-1]))
    if main is None:
        return
    phase = main.calls[0]
    main_is_variant = any(_genotype(phase))
    for candidate, other_alt, annotation in matches:
        call = candidate.calls[0]
        genotype = set(_genotype(call))
        if "HP" in phase and "HP" in call:
            in_phase = phase["HP"] == call["HP"]
        else:
            in_phase = main_is_variant and len(genotype) == 1 and bool(genotype - {0})
        position = _protein_position(annotation)
        if in_phase and position:
            nearby = _tabix_records(somatic, candidate.chromosome, candidate.position - 1, candidate.position)
            yield dict(candidate.location_fields(other_alt), amino_acid_change=annotation["Amino_acids"],
                       codon_change=annotation["Codons"], protein_position=position,
                       type="somatic" if next(iter(nearby), None) is not None else "germline",
                       main_somatic_variant=index)


def _atomic_csv(stack, path, columns):
    path = Path(path)
    stream = stack.enter_context(NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=path.parent, delete=False))
    pending = Path(stream.name)
    stack.callback(pending.unlink, missing_ok=True)
    writer = csv.DictWriter(stream, columns, delimiter="\t", restval="NA")
    writer.writeheader()
    return writer, stream, pending, path


def write_variant_inputs(source, output, *, sample=None, normal_sample=None, pass_only=False, biotypes=("protein_coding",),
                         phased=None, proximal_output=None, flanking_bases=None):
    """Write the normalized variant inputs and, when supplied, their phased neighbors."""
    if phased and (not proximal_output or not flanking_bases):
        raise ValueError("A phased input requires a proximal output TSV and nonzero flanking bases")
    with ExitStack() as stack:
        stream = stack.enter_context(_open_vcf(source))
        header = _header(stream)
        if not header.samples or "GT" not in header.formats:
            raise ValueError("Input VCF has no sample genotypes")
        missing = REQUIRED_CSQ - set(header.fields)
        if missing:
            raise ValueError(f"Input VCF is missing VEP annotations: {', '.join(sorted(missing))}")
        if len(header.samples) == 1:
            if normal_sample is not None:
                raise ValueError("Input VCF has just one sample but a normal sample was requested")
            sample = header.samples[0]
        if sample not in header.samples or (normal_sample and normal_sample not in header.samples):
            raise ValueError("Requested tumor or normal sample is missing from the input VCF")
        tumor_idx = header.samples.index(sample)
        normal_idx = header.samples.index(normal_sample) if normal_sample is not None else None
        variant_table = _atomic_csv(stack, output, VARIANT_COLUMNS)
        tables = [variant_table]
        if phased:
            with _open_vcf(phased) as phase_stream:
                phase_header = _header(phase_stream)
            if len(phase_header.samples) != 1:
                raise ValueError("Input phased VCF must contain one sample")
            phase_index = stack.enter_context(TabixFile(str(phased)))
            somatic_index = stack.enter_context(TabixFile(str(source)))
            nearby_table = _atomic_csv(stack, proximal_output, PHASED_COLUMNS)
            tables.append(nearby_table)

        count = 0
        for line in stream:
            if not line.strip():
                continue
            site = _record(line, header)
            tumor = site.calls[tumor_idx]
            genotype = set(_genotype(tumor))
            if not genotype or (pass_only and site.filters not in {".", "PASS"}):
                continue
            for alt_number, alt in enumerate(site.alleles, 1):
                if alt_number not in genotype:
                    continue
                coverage = {}
                for prefix, call, is_rna in (("tdna", tumor, False), ("trna", tumor, True),
                                             ("normal", site.calls[normal_idx] if normal_idx is not None else None, False)):
                    if call is not None:
                        coverage[f"{prefix}_depth"], coverage[f"{prefix}_vaf"] = _coverage(
                            call, alt_number - 1, len(site.alleles), header.formats, is_rna)
                for entry in site.consequence_annotations(alt, deletion_alias=True):
                    kind = _variant_kind(entry, site.reference, alt)
                    position = _protein_position(entry)
                    if not kind or not position:
                        continue
                    frameshift = entry["FrameshiftSequence"]
                    amino = entry["Amino_acids"]
                    if not (frameshift if kind == "FS" else amino):
                        continue
                    change = f"{site.reference}/{alt}" if kind == "FS" else amino
                    transcript = entry["Feature"]
                    gene = entry["SYMBOL"] or entry["Gene"]
                    count += 1
                    index = f"{count}.{gene}.{transcript}.{kind}.{position}{change}"
                    if phased:
                        nearby_table[0].writerows(_proximal_variants(site, alt, transcript, index, flanking_bases,
                                                                  phase_index, phase_header, somatic_index, pass_only))
                    biotype = entry["BIOTYPE"]
                    if biotype and biotype not in biotypes:
                        continue
                    wildtype = entry["WildtypeProtein"]
                    if "*" in wildtype:
                        logging.warning("Transcript WildtypeProtein sequence contains internal stop codon. These can occur in "
                                        "Ensembl transcripts of the biotype polymorphic_pseudogene. Skipping.")
                        continue
                    if not amino:
                        continue
                    delta = len(frameshift) - len(wildtype)
                    row = dict(site.location_fields(alt), gene_name=gene, transcript_name=transcript,
                               transcript_support_level=(entry["TSL"] or "NA") if header.supported_tsl else "Not Supported",
                               transcript_length=len(wildtype), biotype=biotype or "NA", amino_acid_change=amino,
                               codon_change=entry["Codons"] or "NA", ensembl_gene_id=entry["Gene"],
                               hgvsc=_hgvs(entry, "HGVSc"), hgvsp=_hgvs(entry, "HGVSp"),
                               wildtype_amino_acid_sequence=wildtype, frameshift_amino_acid_sequence=frameshift,
                               fusion_amino_acid_sequence="", variant_type=kind, protein_position=position, index=index,
                               protein_length_change=(f"{delta:+d}" if delta else "0") if frameshift else "",
                               gene_expression=_expressions(tumor, "GX", {entry["Gene"], gene}),
                               transcript_expression=_expressions(tumor, "TX", {transcript}), **coverage)
                    variant_table[0].writerow(row)
        for _, output_stream, pending, destination in tables:
            output_stream.close()
            pending.replace(destination)


class VariantInputConverter:
    """Adapter at the workflow's annotated-VCF entry point."""

    def __init__(self, **request):
        self.request = request

    def execute(self):
        options = self.request
        write_variant_inputs(options["input_file"], options["output_file"],
                             sample=options.get("sample_name"), normal_sample=options.get("normal_sample_name"),
                             pass_only=options.get("pass_only", False), biotypes=options.get("biotypes", ("protein_coding",)),
                             phased=options.get("proximal_variants_vcf"), proximal_output=options.get("proximal_variants_tsv"),
                             flanking_bases=options.get("flanking_bases"))


class SpliceVariantInputConverter:
    """Render annotated splice variants, including non-protein-altering consequences."""

    def __init__(self, *, input_file, output_file, sample_name, normal_sample_name=None, pass_only=False):
        self.source, self.output = input_file, output_file
        self.sample, self.normal_sample = sample_name, normal_sample_name
        self.pass_only = pass_only

    def execute(self):
        with ExitStack() as stack:
            stream = stack.enter_context(_open_vcf(self.source))
            header = _header(stream)
            if self.sample not in header.samples or (self.normal_sample and self.normal_sample not in header.samples):
                raise ValueError("Requested tumor or normal sample is missing from the splice VCF")
            tumor_idx = header.samples.index(self.sample)
            normal_idx = header.samples.index(self.normal_sample) if self.normal_sample else None
            writer, target, pending, output = _atomic_csv(stack, self.output, SPLICE_VARIANT_COLUMNS)
            for line in stream:
                if not line.strip():
                    continue
                site = _record(line, header)
                if self.pass_only and site.filters not in {".", "PASS"}:
                    continue
                tumor = site.calls[tumor_idx]
                genotype = set(_genotype(tumor))
                for alt_number, alt in enumerate(site.alleles, 1):
                    if alt_number not in genotype:
                        continue
                    coverage = {}
                    normal = site.calls[normal_idx] if normal_idx is not None else None
                    for prefix, call, rna in (("tdna", tumor, False), ("trna", tumor, True), ("normal", normal, False)):
                        if call is not None:
                            coverage[f"{prefix}_depth"], coverage[f"{prefix}_vaf"] = _coverage(
                                call, alt_number - 1, len(site.alleles), header.formats, rna)
                    for entry in site.consequence_annotations(alt, deletion_alias=True):
                        biotype = entry.get("BIOTYPE", "")
                        if biotype and biotype != "protein_coding":
                            continue
                        transcript, gene, gene_id = entry["Feature"], entry["SYMBOL"], entry["Gene"]
                        writer.writerow(dict(
                            site.location_fields(alt), gene_name=gene, transcript_name=transcript,
                            transcript_support_level=entry.get("TSL") or "NA", biotype=biotype or "NA",
                            amino_acid_change=entry.get("Amino_acids") or "NA", codon_change=entry.get("Codons") or "NA",
                            ensembl_gene_id=gene_id, hgvsc=_hgvs(entry, "HGVSc"),
                            hgvsp=_hgvs(entry, "HGVSp"), variant_type=entry["Consequence"],
                            protein_position=_protein_position(entry) or entry.get("Protein_position", ""),
                            transcript_expression=_expressions(tumor, "TX", {transcript}),
                            gene_expression=_expressions(tumor, "GX", {gene, gene_id}), **coverage,
                        ))
            target.close()
            pending.replace(output)
