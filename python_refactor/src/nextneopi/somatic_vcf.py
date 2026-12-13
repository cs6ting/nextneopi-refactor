"""Write unfiltered VCF records from the Python somatic genotyper."""

from contextlib import ExitStack
from collections.abc import Iterable
from decimal import Decimal, ROUND_HALF_UP, localcontext
from math import inf, isfinite, log10
from pathlib import Path

import pysam

from .somatic_likelihoods import SomaticEvidence
from .somatic_region import Locus


def vcf_float(value: float) -> float:
    """Round to the numeric precision used when the upstream VCF publishes a field."""
    if not isfinite(value):
        return value
    if abs(value) < 1e-20:
        return 0.
    decimal = Decimal(str(value))
    power = -2 if value >= 1. else -3 if value >= .01 else decimal.adjusted() - 3
    with localcontext() as context:
        context.prec = max(context.prec, decimal.adjusted() - power + 2)
        return float(decimal.quantize(Decimal(1).scaleb(power), rounding=ROUND_HALF_UP))


def trim_alleles(start: int, alleles: tuple[str, ...]) -> tuple[int, tuple[str, ...]]:
    """Reduce shared padding while retaining at least one base in every allele."""
    if any(allele == "*" or allele.startswith("<") for allele in alleles):
        return start, alleles
    while min(map(len, alleles)) > 1 and len({allele[-1] for allele in alleles}) == 1:
        alleles = tuple(allele[:-1] for allele in alleles)
    while min(map(len, alleles)) > 1 and len({allele[0] for allele in alleles}) == 1:
        start += 1
        alleles = tuple(allele[1:] for allele in alleles)
    return start, alleles


def _features_at(source: pysam.VariantFile | None, contig: str, start: int):
    if source is not None and contig in source.header.contigs:
        yield from (record for record in source.fetch(contig, start, start + 1) if record.start == start)


def _population_af(source: pysam.VariantFile | None, contig: str, start: int,
                   alleles: tuple[str, ...], default_af: float) -> tuple[float, ...]:
    frequencies = dict.fromkeys(alleles[1:], default_af)
    ref = alleles[0]
    for record in _features_at(source, contig, start):
        entries = record.info.get("AF") if "AF" in record.info else None
        if entries is None or record.alts is None:
            continue
        entries = entries if isinstance(entries, tuple) else (entries,)
        if len(entries) != len(record.alts):
            continue
        if not (record.ref.startswith(ref) or ref.startswith(record.ref)):
            continue
        padded_ref = max((ref, record.ref), key=len)
        target_by_padded_alt = {
            allele if allele == "*" else allele + padded_ref[len(ref):]: allele for allele in frequencies
        }
        for allele, value in zip(record.alts, entries, strict=True):
            padded_alt = allele if allele == "*" else allele + padded_ref[len(record.ref):]
            if padded_alt in target_by_padded_alt and value is not None and 0 <= value <= 1:
                frequencies[target_by_padded_alt[padded_alt]] = value
    return tuple(-log10(value) if value else inf for value in frequencies.values())


def somatic_header(lengths: dict[str, int], tumor: str, normal: str | None) -> pysam.VariantHeader:
    header = pysam.VariantHeader()
    header.add_meta("source", "nextneopi-somatic")
    for contig, length in lengths.items():
        header.contigs.add(contig, length=length)
    info_fields = {
        "TLOD": ("A", "Float", "Tumor log10 odds of an alternate allele"),
        "NLOD": ("A", "Float", "Normal log10 odds in favor of homozygous reference"),
        "NALOD": ("A", "Float", "Normal sample artifact log10 odds"),
        "POPAF": ("A", "Float", "Negative log10 of the population allele frequency"),
        "PON": (0, "Flag", "Site found in the supplied panel of normals"),
        "DP": (1, "Integer", "Depth of reads supporting emitted alleles"),
        "MBQ": ("R", "Integer", "Median base quality"),
        "MMQ": ("R", "Integer", "Median mapping quality"),
        "MFRL": ("R", "Integer", "Median fragment length"),
        "MPOS": ("A", "Integer", "Median distance to the end of the read"),
        "AS_SB_TABLE": (1, "String", "Reference and alternate forward and reverse fragment counts"),
        "ECNT": (1, "Integer", "Number of candidate somatic events in the active region"),
        "ECNTH": ("A", "Integer", "Number of candidate somatic events on the supported haplotype"),
        "AS_UNIQ_ALT_READ_COUNT": ("A", "Integer", "Number of reads with unique start and mate end positions for each alt at a variant site"),
        "STR": (0, "Flag", "Variant is a short tandem repeat"),
        "RU": (1, "String", "Tandem repeat unit"),
        "RPA": ("R", "Integer", "Tandem repeat counts per allele"),
        "GERMQ": (1, "Integer", "Phred-scaled confidence that the alternate alleles are not germline"),
        "ROQ": (1, "Float", "Phred-scaled confidence that the alternate alleles are not orientation artifacts"),
        "STRQ": (1, "Integer", "Phred-scaled confidence that the alternate alleles are not slippage artifacts"),
        "CONTQ": (1, "Float", "Phred-scaled confidence that the alternate alleles are not contamination"),
    }
    for key, (number, field_type, description) in info_fields.items():
        header.info.add(key, number, field_type, description)
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("AD", "R", "Integer", "Depth of informative reads for each allele")
    header.formats.add("AF", "A", "Float", "Posterior mean fraction of each alternate allele")
    header.formats.add("DP", 1, "Integer", "Read depth of the sample")
    header.formats.add("F1R2", "R", "Integer", "Read counts in F1R2 orientation")
    header.formats.add("F2R1", "R", "Integer", "Read counts in F2R1 orientation")
    header.formats.add("FAD", "R", "Integer", "Allelic depth by fragment")
    header.formats.add("SB", 4, "Integer", "Reference and alternate forward and reverse read counts")
    header.formats.add("PGT", 1, "String", "Physical phasing genotype")
    header.formats.add("PID", 1, "String", "Physical phasing identifier")
    header.formats.add("PS", 1, "Integer", "Position of the first variant in the phase set")
    for sample in sorted((tumor, normal) if normal is not None else (tumor,)):
        header.add_sample(sample)
        header.add_meta("normal_sample" if sample == normal else "tumor_sample", sample)
    return header


def somatic_record(
    writer: pysam.VariantFile, contig: str, locus: Locus, result: SomaticEvidence,
    tumor: str, normal: str | None, germline_source: pysam.VariantFile | None,
    panel_source: pysam.VariantFile | None, *, gatk_precision: bool = False,
) -> pysam.VariantRecord:
    emitted = result.emitted_alternates
    original_alleles = tuple(locus.alleles[i] for i in (0, *emitted))
    start, alleles = trim_alleles(locus.position, original_alleles)
    record = writer.new_record(contig=contig, start=start, alleles=alleles)
    number = vcf_float if gatk_precision else float
    for key, odds in (("TLOD", result.tumor_lod), ("NLOD", result.normal_lod),
                      ("NALOD", result.normal_artifact_lod)):
        if odds is not None:
            record.info[key] = tuple(number(odds[i - 1]) for i in emitted)
    default_af = 1e-6 if normal is not None else 5e-8
    frequencies = _population_af(germline_source, contig, locus.position, original_alleles, default_af)
    record.info["POPAF"] = tuple(map(number, frequencies))
    if next(_features_at(panel_source, contig, locus.position), None) is not None:
        record.info["PON"] = True
    for sample, call in ((tumor, result.tumor), (normal, result.normal)):
        if sample is not None and call is not None:
            record.samples[sample]["GT"] = call.genotype
            record.samples[sample]["AD"] = call.depths
            record.samples[sample]["AF"] = tuple(map(number, call.fractions))
    if result.annotations is not None:
        for key, value in result.annotations.info.items():
            record.info[key] = value
        for sample, fields in result.annotations.samples.items():
            for key, value in fields.items():
                record.samples[sample][key] = value
            if phase := fields.get("PGT"):
                genotype = record.samples[sample]["GT"]
                if len(genotype) == 2 and genotype[0] != genotype[1] and phase == "1|0":
                    record.samples[sample]["GT"] = genotype[::-1]
                record.samples[sample].phased = True
    return record


def write_somatic_calls(
    output: Path, lengths: dict[str, int], batches: Iterable[tuple[str, Iterable[tuple[Locus, SomaticEvidence]]]],
    tumor: str, normal: str | None, *, germline: Path | None = None, panel: Path | None = None,
    gatk_precision: bool = False,
) -> None:
    """Write coordinate-ordered batches of unfiltered calls and index compressed output."""
    from .vcf_shards import publish_vcf

    if not output.name.endswith((".vcf", ".vcf.gz")):
        raise ValueError("Somatic VCF output must end in .vcf or .vcf.gz")
    header = somatic_header(lengths, tumor, normal)
    with ExitStack() as stack, publish_vcf(output) as staged:
        germline_source = stack.enter_context(pysam.VariantFile(germline)) if germline is not None else None
        panel_source = stack.enter_context(pysam.VariantFile(panel)) if panel is not None else None
        with pysam.VariantFile(staged, "w", header=header) as writer:
            for contig, evidence in batches:
                records = (somatic_record(writer, contig, locus, result, tumor, normal, germline_source, panel_source,
                                          gatk_precision=gatk_precision)
                           for locus, result in evidence if result.emitted_alternates)
                for record in sorted(records, key=lambda item: item.start):
                    writer.write(record)


def write_somatic_vcf(
    output: Path, contig: str, contig_length: int, evidence: list[tuple[Locus, SomaticEvidence]],
    tumor: str, normal: str | None, *, germline: Path | None = None, panel: Path | None = None,
) -> None:
    """Write the emitted calls from a single local assembly."""
    write_somatic_calls(output, {contig: contig_length}, ((contig, evidence),), tumor, normal,
                        germline=germline, panel=panel)
