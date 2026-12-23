"""Prepare per-base HLA coverage for a genotype selected from mapped reads."""

from collections import defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from functools import lru_cache
from itertools import accumulate
from pathlib import Path

import numpy as np
import pysam

from .hla_alignment import YARA_LIBRARY_BATCH, _template_name
from .hla_pairing import recover_mate
from .optitype_reference import reference_id, reference_rows, text


@dataclass(frozen=True)
class AlleleCoverage:
    identifier: str
    title: str
    locus: str
    exons: tuple[tuple[int, int], ...]
    depth: np.ndarray


def _alignment_positions(path: Path):
    placements = {}
    details = {}
    with pysam.AlignmentFile(str(path), "r" if path.suffix == ".sam" else "rb") as alignments:
        names = tuple(map(reference_id, alignments.references))
        programs = alignments.header.to_dict().get("PG", [])
        program = programs[0] if programs else {}
        uses_xa = program.get("ID", "").lower() == "yara" and "-os" not in program.get("CL", "").split()
        for read in alignments.fetch(until_eof=True):
            if read.is_unmapped:
                continue
            name = read.query_name
            if name not in placements:
                placements[name] = {}
                details[name] = bool(read.get_tag("NM")), read.query_length
                if uses_xa and read.has_tag("XA"):
                    for item in read.get_tag("XA").split(";"):
                        if item:
                            allele, start, *_ = item.split(",")
                            placements[name][reference_id(allele)] = int(start) - 1
            placements[name][names[read.reference_id]] = read.reference_start
    return placements, details


def _pairing(alignments: tuple[Path, ...]):
    ends = tuple(_alignment_positions(alignment) for alignment in alignments)
    if len(ends) == 1:
        ends += (({}, {}),)
    ((first, first_details), (second, second_details)) = ends
    if len({name[-1:] for name in first}) == len({name[-1:] for name in second}) == 1:
        first = {name[:-1]: hits for name, hits in first.items()}
        second = {name[:-1]: hits for name, hits in second.items()}
        first_details = {name[:-1]: values for name, values in first_details.items()}
        second_details = {name[:-1]: values for name, values in second_details.items()}
    for name in first.keys() | second.keys():
        left, right = first.get(name, {}), second.get(name, {})
        joint = left.keys() & right.keys()
        if joint:
            category, alleles = 0, joint
        elif not left or not right:
            category, alleles = 1, left.keys() | right.keys()
        else:
            category, alleles = 2, left.keys() | right.keys()
        yield category, alleles, ((left, first_details.get(name)), (right, second_details.get(name)))


def allele_coverage(alignments: tuple[Path, ...], selected: tuple[str, ...], metadata: Path,
                    features_path: Path, *, rna: bool) -> tuple[AlleleCoverage, ...]:
    return _coverage_profiles(_pairing(alignments), selected, metadata, features_path, rna=rna)


def panel_coverage(panel, reads, hits, selected, metadata, features_path, *, rna, library=None, library_blocks=None, retained=None):
    """Align selected FASTQ evidence in panel coordinates for the same coverage report."""
    wanted = set(selected)
    rescue_libraries = (None if library_blocks is None else
                        tuple(accumulate(library_blocks, lambda previous, current: current or previous)))

    def templates():
        if retained is not None:
            yield from retained
            return
        with ExitStack() as resources:
            streams = [resources.enter_context(pysam.FastxFile(str(path))) for path in reads]
            for index, ends in enumerate(zip(*streams, strict=True)):
                name = _template_name(ends[0].name) if len(ends) == 2 else ends[0].name
                if any(name in side for side in hits):
                    yield index, name, tuple(record.sequence.encode("ascii") for record in ends)

    # Mate rescue mutates the result; copy cached placements per occurrence.
    place = lru_cache(maxsize=32768 if rna else 0)(panel.coverage_placements)

    def pairing():
        for index, name, sequences in templates():
            left = hits[0].get(name, frozenset())
            right = hits[1].get(name, frozenset()) if len(sequences) == 2 else frozenset()
            common = left & right
            supported = common or (left | right)
            target = supported & wanted
            if not target:
                continue
            category = 0 if common else 2 if left and right else 1
            aligned = [place(sequence, frozenset(target & alleles)).copy()
                       for sequence, alleles in zip(sequences, (left, right))]
            active_library = (rescue_libraries[index // YARA_LIBRARY_BATCH]
                              if rescue_libraries is not None else library)
            if active_library is not None and len(aligned) == 2 and common:
                for side in (0, 1):
                    for allele in (common & target) - aligned[side].keys():
                        anchor = aligned[1 - side].get(allele)
                        if anchor is not None:
                            placement = recover_mate(anchor, sequences[side], panel.references[anchor.contig],
                                                     active_library)
                            if placement is not None:
                                aligned[side][allele] = placement
            placements = []
            for sequence, observed in zip(sequences, aligned, strict=True):
                positions = {allele: hit.start for allele, hit in observed.items()}
                if positions:
                    mismatched = bool(min(hit.edits for hit in observed.values()))
                    placements.append((positions, (mismatched, len(sequence))))
            if placements:
                yield category, supported, tuple(placements)

    return _coverage_profiles(pairing(), selected, metadata, features_path, rna=rna)


def _coverage_profiles(pairings, selected, metadata, features_path, *, rna):
    metadata_rows = {reference_id(row["id"]): (text(row["type"]), text(row["locus"]))
                     for row in reference_rows(metadata, "table", {"id", "type", "locus"})}
    features = defaultdict(dict)
    for row in reference_rows(features_path, "features", {"id", "feature", "number", "length"}):
        features[reference_id(row["id"])][text(row["feature"]), int(row["number"])] = int(row["length"])
    regions = (("exon", 2), ("exon", 3)) if rna else (
        ("intron", 1), ("exon", 2), ("intron", 2), ("exon", 3), ("intron", 3))
    profiles = {}
    for allele in selected:
        base, _, partner = allele.partition("_")
        title, locus = metadata_rows[base]
        if partner:
            title += f" (introns from {metadata_rows[partner][0]})"
        lengths = features[partner] | features[base] if partner else features[base]
        exons, length = [], 0
        for region in regions:
            end = length + lengths.get(region, 0)
            if region[0] == "exon" and end > length:
                exons.append((length, end))
            length = end
        profiles[allele] = AlleleCoverage(allele, title, locus, tuple(exons),
                                         np.zeros((2, 3, len(selected), length + 1), dtype=np.int64))

    wanted, ambiguity = set(selected), 1
    for category, hits, placements in pairings:
        evidence = hits & wanted
        n = len(evidence)
        ambiguity = max(ambiguity, n)
        for positions, details in placements:
            if details is None:
                continue
            mismatches, length = details
            for allele in positions.keys() & evidence:
                depth = profiles[allele].depth[int(mismatches), category, n - 1]
                start = positions[allele]
                if 0 <= start < len(depth) - 1:
                    depth[start] += 1
                    depth[min(start + length, len(depth) - 1)] -= 1
    return tuple(AlleleCoverage(profile.identifier, profile.title, profile.locus, profile.exons,
                                np.cumsum(profile.depth[:, :, :ambiguity, :-1], axis=-1))
                 for profile in profiles.values())


def plot_allele_coverage(profiles: tuple[AlleleCoverage, ...], output: Path) -> None:
    from reportlab.lib.colors import HexColor
    from reportlab.pdfgen.canvas import Canvas

    labels = tuple(f"{pairing}, {error}, {specificity}"
                   for error in ("no mismatches", "mismatched")
                   for pairing in ("paired", "unpaired")
                   for specificity in ("unique", "ambiguous"))
    colors = ("#42b849", "#6cd471", "#db9b00", "#edc65e",
              "#d94a4a", "#f78282", "#1f8daf", "#69b8d3")
    figure = Canvas(str(output), pagesize=(1008, 720), invariant=1)
    figure.setTitle("HLA allele coverage")
    by_locus = defaultdict(list)
    for profile in sorted(profiles, key=lambda p: p.title):
        by_locus[profile.locus].append(profile)
    for row, locus in enumerate(("A", "B", "C")):
        for column, profile in enumerate(by_locus[locus]):
            x0, y0 = 58 + 496 * column, 485 - 207 * row
            width, height = 426, 160
            depth = profile.depth
            length = depth.shape[-1]
            if not length:
                continue
            shared_weights = 1 / np.arange(2, depth.shape[2] + 1)
            unique = depth[:, :, 0]
            ambiguous = (depth[:, :, 1:] * shared_weights[np.newaxis, np.newaxis, :, np.newaxis]).sum(axis=2)
            series = np.stack((unique[:, 0], ambiguous[:, 0], unique[:, 1:].sum(axis=1),
                               ambiguous[:, 1:].sum(axis=1)), axis=1).reshape(8, length)
            cumulative = np.cumsum(series, axis=0)
            ceiling = max(1, int(np.ceil(np.log10(max(1.0, float(cumulative[-1].max()))))))
            log_minimum = np.log10(0.5)
            scaled = np.log10(np.maximum(cumulative, 0.5))
            ys = y0 + (scaled - log_minimum) * height / (ceiling - log_minimum)
            xs = x0 + np.arange(1, length + 1) * width / length
            figure.setFillColor(HexColor("#eceef0"))
            for start, end in profile.exons:
                figure.rect(x0 + start * width / length, y0, (end - start) * width / length, height,
                            stroke=0, fill=1)
            figure.setFont("Helvetica", 9)
            figure.setFillColor(HexColor("#26323a"))
            figure.setStrokeColor(HexColor("#d5dce1"))
            for power in range(ceiling + 1):
                y = y0 + (power - log_minimum) * height / (ceiling - log_minimum)
                figure.line(x0, y, x0 + width, y)
                figure.drawRightString(x0 - 6, y - 3, str(10 ** power))
            lower = np.full(length, y0)
            for color, upper in zip(colors, ys, strict=True):
                outline = figure.beginPath()
                outline.moveTo(float(xs[0]), float(lower[0]))
                for x, y in zip(xs, upper, strict=True):
                    outline.lineTo(float(x), float(y))
                for x, y in zip(xs[::-1], lower[::-1], strict=True):
                    outline.lineTo(float(x), float(y))
                outline.close()
                figure.setFillColor(HexColor(color))
                figure.drawPath(outline, stroke=0, fill=1)
                lower = upper
            figure.setStrokeColor(HexColor("#65737c"))
            figure.setFillColor(HexColor("#26323a"))
            figure.line(x0, y0, x0 + width, y0)
            for position in np.linspace(0, length, 5, dtype=int):
                figure.drawCentredString(x0 + position * width / length, y0 - 13, str(position))
            figure.setFont("Helvetica-Bold", 10)
            figure.drawString(x0, y0 + height + 8, profile.title)
    figure.setFont("Helvetica", 9)
    for index, (label, color) in enumerate(zip(labels, colors, strict=True)):
        x, y = 58 + (index % 4) * 231, 35 - (index // 4) * 14
        figure.setFillColor(HexColor(color))
        figure.rect(x, y, 7, 7, stroke=0, fill=1)
        figure.setFillColor(HexColor("#26323a"))
        figure.drawString(x + 11, y, label)
    figure.save()
