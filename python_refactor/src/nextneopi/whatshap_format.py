"""Convert a two-sample WhatsHap HP VCF to the NeoDisc phasing format."""

from argparse import ArgumentParser
from pathlib import Path
import re

from .variant_tranches import open_vcf
from .vcf_shards import publish_vcf


FORMAT = "GT:AD:DP:PID:PGT:HP:PQ"
PHASING_METADATA = (
    '##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group">',
    '##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another">',
    '##FORMAT=<ID=HP,Number=.,Type=String,Description="Read-backed phasing haplotype identifiers">',
    '##FORMAT=<ID=PQ,Number=1,Type=Integer,Description="Phasing quality">',
    "##source=FormatPhasedVCF",
)
FILTER_METADATA = (
    '##FILTER=<ID=INCL,Description="Variant included (identified by more than one variant calling algorithm)">',
    '##FILTER=<ID=EXCL,Description="Variant excluded (identified by only one variant calling algorithm)">',
    "##source=FilterVariants",
    '##INFO=<ID=IN_VCF,Number=1,Type=String,Description="Whether the variant was already present in the input VCF as an included variant">',
    "##source=WriteGenePanelVCF.py",
)
METADATA_ID = re.compile(r"^##([A-Za-z0-9_]+)=<ID=([^,>]+),")
NUMBER = re.compile(r"(\d+)")


def _metadata_key(line: str) -> str | tuple[str, str]:
    match = METADATA_ID.match(line)
    return match.groups() if match else line


def _locus_order(locus: tuple[str, str]) -> list[int | str]:
    return [int(part) if part.isdecimal() else part for part in NUMBER.split("|".join(locus))]


def _format_sample(sample: dict[str, str], genotype: str, order: dict[str, tuple[str, ...]]) -> str:
    alleles = genotype.split("/")
    if len(alleles) == 1:
        alleles *= 2
    gt = "/".join(str(int(allele)) for allele in alleles)
    ad = ",".join(str(int(depth)) for depth in sample["AD"].split(","))
    hp = sample.get("HP", ".")
    pid = sample.get("PID", ".")
    pgt = sample.get("PGT", ".")
    if hp not in ("", "."):
        haplotypes = tuple(hp.split(","))
        pid = haplotypes[0].partition("-")[0]
        # NeoDisc initializes the phase order at the first encounter, visiting germline first.
        initial_order = order.setdefault(pid, haplotypes)
        pgt = "|".join(str(initial_order.index(haplotype)) for haplotype in haplotypes)
    return ":".join((gt, ad, sample.get("DP", "."), pid, pgt, hp, "."))


def format_whatshap_vcf(source: Path, output: Path, *, germline: str, tumor: str,
                        minimum_callers: int | None = None) -> None:
    """Write compatible phasing tags and optionally filter a case with no external gene panel."""
    if minimum_callers is not None and minimum_callers < 1:
        raise ValueError("Minimum caller support must be positive")
    with open_vcf(source) as stream:
        metadata = {}
        for raw in stream:
            line = raw.rstrip("\r\n")
            if line.startswith("#CHROM\t"):
                columns = line.split("\t")
                break
            if not line.startswith("##"):
                raise ValueError(f"Missing VCF column header in {source}")
            metadata.setdefault(_metadata_key(line), line)
        else:
            raise ValueError(f"Missing VCF column header in {source}")
        if germline == tumor or set(columns[9:]) != {germline, tumor} or len(columns) != 11:
            raise ValueError(f"Expected two VCF samples {germline!r} and {tumor!r} in {source}")
        germline_index, tumor_index = columns.index(germline, 9), columns.index(tumor, 9)
        rows = {}
        for raw in stream:
            fields = raw.rstrip("\r\n").split("\t")
            locus = fields[0], fields[1]
            if locus in rows:
                continue
            keys = fields[8].split(":")
            calls = tuple(dict(zip(keys, fields[index].split(":"))) for index in (germline_index, tumor_index))
            genotypes = tuple(call["GT"].replace("|", "/") for call in calls)
            if any(genotype in (".", "./.") for genotype in genotypes):
                continue
            rows[locus] = fields, calls, genotypes

    for line in PHASING_METADATA:
        metadata.setdefault(_metadata_key(line), line)
    swap_samples = minimum_callers is not None and germline_index > tumor_index
    if minimum_callers is not None:
        for line in FILTER_METADATA:
            metadata.setdefault(_metadata_key(line), line)
        if swap_samples:
            columns[9], columns[10] = columns[10], columns[9]
    phase_order = {}
    output.parent.mkdir(parents=True, exist_ok=True)
    with publish_vcf(output) as plain, plain.open("w", encoding="utf-8") as target:
        target.write("\n".join(metadata.values()) + "\n")
        target.write("\t".join(columns) + "\n")
        for locus in sorted(rows, key=_locus_order):
            fields, calls, genotypes = rows[locus]
            fields[8] = FORMAT
            fields[germline_index] = _format_sample(calls[0], genotypes[0], phase_order)
            fields[tumor_index] = _format_sample(calls[1], genotypes[1], phase_order)
            if minimum_callers is not None:
                info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
                if not {"NB_CALLERS", "CALLERS", "TYPE"}.issubset(info):
                    raise ValueError(f"Missing caller information at {locus[0]}:{locus[1]}")
                fields[6] = "INCL" if int(info["NB_CALLERS"]) >= minimum_callers else "EXCL"
            if swap_samples:
                fields[9], fields[10] = fields[10], fields[9]
            target.write("\t".join(fields) + "\n")


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--germline", required=True)
    parser.add_argument("--tumor", required=True)
    parser.add_argument("--minimum-callers", type=int, help="emit filtered final VCF for a case without a gene panel")
    arguments = parser.parse_args()
    format_whatshap_vcf(arguments.input, arguments.output, germline=arguments.germline, tumor=arguments.tumor,
                        minimum_callers=arguments.minimum_callers)


if __name__ == "__main__":
    main()
