"""Apply the VarScan 2.4.6 mainline false-positive filter to a VCF."""

from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory


_FILTERS = """##FILTER=<ID=VarCount,Description="Fewer than 4 variant-supporting reads">
##FILTER=<ID=VarFreq,Description="Variant allele frequency below 0.05">
##FILTER=<ID=VarReadPos,Description="Relative average read position < 0.1">
##FILTER=<ID=VarDist3,Description="Average distance to effective 3' end < 0.1">
##FILTER=<ID=VarMMQS,Description="Average mismatch quality sum for variant reads > 100">
##FILTER=<ID=VarMapQual,Description="Average mapping quality of variant reads < 15">
##FILTER=<ID=VarBaseQual,Description="Average base quality of variant reads < 15">
##FILTER=<ID=Strand,Description="Strand representation of variant reads < 0.01">
##FILTER=<ID=RefMapQual,Description="Average mapping quality of reference reads < 15">
##FILTER=<ID=RefBaseQual,Description="Average base quality of reference reads < 15">
##FILTER=<ID=MMQSdiff,Description="Mismatch quality sum difference (ref - var) > 50">
##FILTER=<ID=MapQualDiff,Description="Mapping quality difference (ref - var) > 50">
##FILTER=<ID=ReadLenDiff,Description="Average supporting read length difference (ref - var) > 0.25">
"""


@dataclass(frozen=True)
class AlleleCounts:
    depth: int
    reads: int
    mapping_quality: float
    base_quality: float
    forward: int
    read_position: float
    mismatch_quality: float
    read_length: float
    distance_from_end: float


def load_counts(path: Path) -> dict[tuple[str, int, str], AlleleCounts]:
    counts = {}
    with path.open() as source:
        for number, line in enumerate(source, 1):
            try:
                chrom, position, _, depth, *entries = line.rstrip("\r\n").split("\t")
                locus = chrom, int(position)
                for entry in entries:
                    fields = entry.split(":")
                    allele, reads = fields[0], int(fields[1])
                    if allele not in {"N", "="} and reads:
                        counts[(*locus, allele)] = AlleleCounts(
                            int(depth), reads, float(fields[2]), float(fields[3]), int(fields[5]),
                            float(fields[7]), float(fields[9]), float(fields[12]), float(fields[13]),
                        )
            except (IndexError, ValueError) as error:
                raise ValueError(f"{path}:{number}: invalid bam-readcount row") from error
    return counts


def failure_reasons(fields: list[str], counts: dict[tuple[str, int, str], AlleleCounts]) -> list[str]:
    chrom, position, _, ref, alternatives = fields[:5]
    pos = int(position)
    alt = alternatives.split(",", 1)[0]
    if len(ref) > 1:
        ref, alt = alt, "-" + ref.replace(alt, "", 1)
    elif len(alt) > 1:
        alt = "+" + alt.replace(ref, "", 1)
    indel = len(ref) > 1 or len(alt) > 1
    reference = counts.get((chrom, pos, ref))
    variant = counts.get((chrom, pos, alt))
    if variant is None and indel:
        # In repeats, bam-readcount may place the same indel at a neighboring anchor.
        for offset in range(1, max(len(ref), len(alt)) + 1):
            variant = counts.get((chrom, pos - offset, alt)) or counts.get((chrom, pos + offset, alt))
            if variant is not None:
                break
    if variant is None:
        return ["NoReadCounts"]

    reasons = []
    if reference is not None and reference.reads >= 2:
        reasons.extend(reason for failed, reason in (
            (reference.read_position < 0.10, "RefReadPos"),
            (reference.distance_from_end < 0.10, "RefDist3"),
            (reference.mapping_quality < 15, "RefMapQual"),
            (reference.mismatch_quality > 100, "RefMMQS"),
            (not indel and reference.read_length < 90, "RefAvgRL"),
        ) if failed)

    total = variant.reads + (reference.reads if reference is not None else 0)
    frequency = variant.reads / variant.depth if variant.depth else float("inf")
    forward_fraction = variant.forward / variant.reads
    reasons.extend(reason for failed, reason in (
        (variant.reads < (2 if total < 10 else 4), "VarCount"),
        (frequency < 0.05, "VarFreq"),
        (variant.read_position < 0.10, "VarReadPos"),
        (variant.distance_from_end < 0.10, "VarDist3"),
        (variant.mismatch_quality > 100, "VarMMQS"),
        (variant.mapping_quality < 15, "VarMapQual"),
        (reference is not None and reference.base_quality < 15, "RefBaseQual"),
        (not indel and variant.base_quality < 15, "VarBaseQual"),
        (not indel and variant.read_length < 90, "VarAvgRL"),
        (variant.reads >= 5 and min(forward_fraction, 1 - forward_fraction) < 0.01, "Strand"),
    ) if failed)

    if reference is not None and reference.reads >= 2 and variant.reads >= 2:
        length_drop = reference.read_length - variant.read_length
        reasons.extend(reason for failed, reason in (
            (reference.base_quality - variant.base_quality > 50, "MaxBAQdiff"),
            (variant.mismatch_quality - reference.mismatch_quality > 50, "MMQSdiff"),
            (reference.mapping_quality - variant.mapping_quality > 50, "MapQualDiff"),
            (length_drop > 0 and length_drop / reference.read_length > 0.25, "ReadLenDiff"),
        ) if failed)
    return reasons


def filter_artifacts(source: Path, readcounts: Path, output: Path, *, rejected: Path | None = None) -> None:
    """Write retained calls and optionally a VCF with the rejection reasons."""
    counts = load_counts(readcounts)
    with TemporaryDirectory(prefix=".varscan-artifacts-", dir=output.parent) as temporary:
        passed_path = Path(temporary) / "passed.vcf"
        failed_path = Path(temporary) / "failed.vcf"
        with ExitStack() as stack:
            variants = stack.enter_context(source.open())
            passed = stack.enter_context(passed_path.open("w"))
            failed = stack.enter_context(failed_path.open("w")) if rejected is not None else None
            for line in variants:
                if line.startswith("#"):
                    header = _FILTERS + line if line.startswith("#CHROM") else line
                    passed.write(header)
                    if failed is not None:
                        failed.write(header)
                    continue
                fields = line.rstrip("\r\n").split("\t")
                reasons = failure_reasons(fields, counts)
                if not reasons:
                    passed.write(line)
                elif failed is not None:
                    fields[6] = ",".join(reasons)
                    failed.write("\t".join(fields) + "\n")
        passed_path.replace(output)
        if rejected is not None:
            failed_path.replace(rejected)
