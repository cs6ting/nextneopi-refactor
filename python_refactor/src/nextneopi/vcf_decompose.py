"""Split a multi-allelic VCF into reference/alternate pairs for RNA evidence."""

from gzip import open as gzip_open
from math import comb
from pathlib import Path
import re

from .vcf_shards import publish_vcf


_FIELD = re.compile(r"##(INFO|FORMAT)=<ID=([^,]+),Number=([^,]+),Type=([^,>]+)")
_ORIGINAL = '##INFO=<ID=OLD_MULTIALLELIC,Number=1,Type=String,Description="Original chr:pos:ref:alt encoding">\n'


def _genotype_indices(allele_count: int, value_count: int, alternate: int):
    ploidy = 1
    while comb(allele_count + ploidy - 1, ploidy) < value_count:
        ploidy += 1
    if comb(allele_count + ploidy - 1, ploidy) != value_count:
        raise ValueError(f"invalid Number=G vector of length {value_count} for {allele_count} alleles")
    yield 0
    index = 0
    for position in range(ploidy, 0, -1):
        # VCF orders the unordered genotypes by their largest allele first.
        index += comb(alternate + position - 1, position)
        yield index


def _project(value, spec, alternate, allele_count, *, info=False):
    if spec is None or value == ".":
        return value
    number, kind = spec
    values = value.split(",")
    if number == "A" and (info or kind != "String"):
        return values[alternate - 1] if len(values) == allele_count - 1 else "."
    if number == "R" and (info or kind != "String"):
        if len(values) != allele_count:
            return "."
        # vt's smart mode projects textual INFO/R to the selected entry.
        return values[alternate] if kind == "String" else f"{values[0]},{values[alternate]}"
    if number == "G" and kind in ("Integer", "Float"):
        return ",".join(values[i] for i in _genotype_indices(allele_count, len(values), alternate))
    return value


def _genotype(value, alternate):
    mapping = {"0": "0", str(alternate): "1"}
    return re.sub(r"\d+", lambda allele: mapping.get(allele[0], "."), value)


def _decompose(fields, info_specs, format_specs):
    alts = fields[4].split(",")
    if len(alts) == 1:
        yield fields
        return
    original = ":".join((fields[0], fields[1], "/".join([fields[3], *alts])))
    original_info = [] if fields[7] == "." else fields[7].split(";")
    allele_count = len(alts) + 1
    formats = fields[8].split(":") if len(fields) > 8 else []

    for alternate, allele in enumerate(alts, 1):
        record = fields[:]
        record[4] = allele
        info = []
        for entry in original_info:
            key, sep, value = entry.partition("=")
            if key != "OLD_MULTIALLELIC":
                info.append(key + sep + _project(value, info_specs.get(key), alternate, allele_count, info=True)
                            if sep else key)
        record[7] = ";".join([*info, f"OLD_MULTIALLELIC={original}"])
        for index in range(9, len(fields)):
            entries = fields[index].split(":")
            record[index] = ":".join(_genotype(value, alternate) if key == "GT" else
                                     _project(value, format_specs.get(key), alternate, allele_count)
                                     for key, value in zip(formats, entries))
        yield record


def decompose_vcf(source: Path, output: Path) -> None:
    """Apply vt smart-mode allele projections to a sorted VCF and index BGZF output."""
    opener = gzip_open if source.suffix == ".gz" else open
    specs: dict[str, dict[str, tuple[str, str]]] = {"INFO": {}, "FORMAT": {}}
    with opener(source, "rt", encoding="utf-8") as stream, publish_vcf(output) as plain, plain.open("w") as target:
        columns_seen = False
        for line in stream:
            if line.startswith("##"):
                match = _FIELD.match(line)
                if match:
                    section, field, number, kind = match.groups()
                    specs[section][field] = number, kind
                target.write(line)
            elif line.startswith("#CHROM\t"):
                columns_seen = True
                if "OLD_MULTIALLELIC" not in specs["INFO"]:
                    target.write(_ORIGINAL)
                target.write(line)
            elif columns_seen:
                try:
                    for record in _decompose(line.rstrip("\r\n").split("\t"), specs["INFO"], specs["FORMAT"]):
                        target.write("\t".join(record) + "\n")
                except (ValueError, IndexError) as error:
                    raise ValueError(f"{source}: invalid variant at {line.split(chr(9), 2)[:2]}") from error
            else:
                raise ValueError(f"{source}: missing VCF column header")
        if not columns_seen:
            raise ValueError(f"{source}: missing VCF column header")
