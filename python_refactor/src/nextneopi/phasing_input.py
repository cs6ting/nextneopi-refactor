"""Prepare the single tumor sample VCF used by read-backed phasing."""

from gzip import open as gzip_open
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .vcf_shards import merge_shards


_INFO = {
    "AC": ("A", "Integer", "Allele count in genotypes, for each ALT allele, in the same order as listed"),
    "AF": ("A", "Float", "Allele Frequency, for each ALT allele, in the same order as listed"),
    "AN": ("1", "Integer", "Total number of alleles in called genotypes"),
    "DP": ("1", "Integer", "Approximate read depth"),
}


def _select_tumor(fields: list[str], sample_index: int) -> list[str]:
    sample = fields[sample_index]
    genotype = dict(zip(fields[8].split(":"), sample.split(":")))
    info = {} if fields[7] == "." else {entry.partition("=")[0]: entry for entry in fields[7].split(";")}
    alleles = [int(index) for index in re.split(r"[/|]", genotype.get("GT", ".")) if index != "."]
    counts = [0] * (0 if fields[4] == "." else len(fields[4].split(",")))
    for index in alleles:
        if index < 0 or index > len(counts):
            raise ValueError(f"{fields[0]}:{fields[1]}: invalid tumor genotype allele index {index}")
        if index:
            counts[index - 1] += 1
    info["AN"] = f"AN={len(alleles)}"
    if counts:
        info["AC"] = "AC=" + ",".join(map(str, counts))
        # VCF numeric representation is immaterial to readers. Keep the common
        # diploid values in the same form as the pinned GATK writer.
        info["AF"] = "AF=" + ",".join(f"{count / len(alleles):.3f}" if alleles else "0.00" for count in counts)
    else:
        info.pop("AC", None)
        info.pop("AF", None)
    depth = genotype.get("DP", ".")
    if depth != "." and genotype.get("FT", ".") in (".", "PASS"):
        info["DP"] = f"DP={int(depth)}"
    return [*fields[:7], ";".join(info[key] for key in sorted(info)), fields[8], sample]


def _write_sample_vcf(source: Path, output: Path, tumor: str, *, somatic: bool) -> None:
    open_vcf = gzip_open if source.suffix == ".gz" else open
    with open_vcf(source, "rt", encoding="utf-8") as stream, output.open("w", encoding="utf-8") as target:
        sample_index = None
        info_ids = set()
        for line in stream:
            if line.startswith("##"):
                if line.startswith("##INFO=<ID="):
                    info_ids.add(line.split(",", 1)[0].removeprefix("##INFO=<ID="))
                target.write(line)
                continue
            if line.startswith("#CHROM\t"):
                columns = line.rstrip("\r\n").split("\t")
                if somatic:
                    if tumor not in columns[9:]:
                        raise ValueError(f"{source}: missing tumor sample {tumor}")
                    sample_index = columns.index(tumor, 9)
                    subset = len(columns) > 10
                    if subset:
                        for key, (number, field_type, description) in _INFO.items():
                            if key not in info_ids:
                                target.write(f'##INFO=<ID={key},Number={number},Type={field_type},Description="{description}">\n')
                else:
                    if len(columns) != 10:
                        raise ValueError(f"{source}: expected a single germline sample")
                    sample_index, subset = 9, False
                target.write("\t".join([*columns[:9], tumor]) + "\n")
                continue
            if sample_index is None:
                raise ValueError(f"{source}: missing VCF sample header")
            if subset:
                fields = _select_tumor(line.rstrip("\r\n").split("\t"), sample_index)
                line = "\t".join(fields) + "\n"
            target.write(line)
        if sample_index is None:
            raise ValueError(f"{source}: missing VCF sample header")


def prepare_phasing_vcf(somatic: Path, germline: Path, tumor: str, dictionary: Path, output: Path) -> None:
    """Select the tumor column, rename the germline sample and merge sorted calls."""
    with TemporaryDirectory(prefix=".phase-vcf-", dir=output.parent) as temporary:
        scratch = Path(temporary)
        selected, renamed = scratch / "tumor.vcf", scratch / "germline.vcf"
        _write_sample_vcf(somatic, selected, tumor, somatic=True)
        _write_sample_vcf(germline, renamed, tumor, somatic=False)
        merge_shards((selected, renamed), output, dictionary)
