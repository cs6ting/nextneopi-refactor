"""Apply nextNEOpi somatic consensus and HLA resolution rules."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
import csv
from gzip import open as gzip_open
from pathlib import Path
import re


CLASS_I = ("HLA-A", "HLA-B", "HLA-C")
HLA_HD_CLASS_I = {*CLASS_I, *("HLA-" + name for name in "EFGHJKLV")}
VCF_FIELD = re.compile(r"##(INFO|FORMAT)=<ID=([^,]+),Number=([^,]+),Type=([^,>]+)")


def _vcf_header(stream):
    meta = []
    contigs = {}
    for line in stream:
        if line.startswith("##"):
            meta.append(line)
            if line.startswith("##contig=<ID="):
                contig = line[len("##contig=<ID="):].split(",", 1)[0].split(">", 1)[0]
                contigs.setdefault(contig, len(contigs))
        elif line.startswith("#CHROM\t"):
            return meta, line, line.rstrip("\r\n").split("\t")[9:], contigs
    raise ValueError(f"{stream.name}: VCF has no column header")


def _vcf_records(stream, contigs):
    previous = None
    for line in stream:
        if line.strip() and not line.startswith("#"):
            values = line.rstrip("\r\n").split("\t")
            if contigs and values[0] not in contigs:
                raise ValueError(f"{stream.name}: undeclared contig {values[0]}")
            key = (contigs.get(values[0], values[0]), int(values[1]))
            if previous is not None and key < previous:
                raise ValueError(f"{stream.name}: records are not sorted in primary VCF order at {values[0]}:{values[1]}")
            previous = key
            yield key, values


def _consensus_rows(readers, contigs):
    streams = [_vcf_records(reader, contigs) for reader in readers]
    pending = [next(stream, None) for stream in streams]
    while any(item is not None for item in pending):
        key = min(item[0] for item in pending if item is not None)
        selected = [index for index, item in enumerate(pending) if item is not None and item[0] == key]
        if selected[0] == 0:
            yield pending[0][1], selected[1:]
        for index in selected:
            pending[index] = next(streams[index], None)


def _convert_primary(row, samples, caller, normal, info):
    formats = row[8].split(":")
    output_order = list(formats)
    if caller == "VS" and "FREQ" in formats:
        if "AF" in formats:
            output_order.remove("FREQ")
        else:
            output_order[formats.index("FREQ")] = "AF"
        for index, sample in enumerate(row[9:], 9):
            values = dict(zip(formats, sample.split(":")))
            frequency = values.pop("FREQ", ".")
            try:
                values["AF"] = str(round(float(frequency.removesuffix("%")) / 100, 3))
            except ValueError:
                pass
            row[index] = ":".join(values.get(key, ".") for key in output_order)
    elif caller == "ST":
        if "GT" not in formats:
            output_order.insert(0, "GT")
        if "AF" not in formats:
            output_order.insert(output_order.index("GT") + 1, "AF")
        alt = row[4].split(",", 1)[0]
        ref_key, alt_key = ((row[3] + "U", alt + "U") if len(row[3]) == len(alt) == 1 else ("TAR", "TIR"))
        for index, (name, sample) in enumerate(zip(samples, row[9:], strict=True), 9):
            values = dict(zip(formats, sample.split(":")))
            counts = [values.get(key, ".").split(",", 1)[0] for key in (ref_key, alt_key)]
            if all(count.isdecimal() for count in counts):
                reference, alternate = map(int, counts)
                depth = reference + alternate
                values["AF"] = str(round(alternate / depth, 3) if depth else 0.0)
            if name == normal:
                values["GT"] = {"ref": "0/0", "het": "1/0", "hom": "1/1"}.get(info.get("NT"), "./.")
            else:
                values["GT"] = "0/1" if info.get("SGT") else "./."
            row[index] = ":".join(values.get(key, ".") for key in output_order)
    row[8] = ":".join(output_order)


def _vcf_compatibility_value(value: str, datatype: str) -> str:
    if datatype not in {"Integer", "Float"}:
        return value
    values = value.split(",")
    if datatype == "Integer":
        try:
            return ",".join(item if item == "." else str(int(item)) for item in values)
        except ValueError:
            pass
    return ",".join(item if item == "." else str(float(item)) for item in values)


def write_somatic_consensus(primary: Path, primary_name: str, confirming: dict[str, Path], normal: str,
                            confirmed: Path, single: Path) -> int:
    """Stream the original coordinate-based caller rule, preserving priority caller records."""
    if primary_name not in {"M1", "M2", "VS", "ST"}:
        raise ValueError(f"Unknown primary variant caller: {primary_name}")
    with ExitStack() as stack:
        inputs = [stack.enter_context((gzip_open if path.suffix in {".gz", ".bgz"} else open)(
            path, "rt", encoding="utf-8")) for path in (primary, *confirming.values())]
        meta, columns, samples, contigs = _vcf_header(inputs[0])
        for source in inputs[1:]:
            _, _, other_samples, other_contigs = _vcf_header(source)
            if sorted(samples) != sorted(other_samples) or contigs.keys() != other_contigs.keys():
                raise ValueError("Input VCF files must use the same samples and contigs")

        declaration = ('##INFO=<ID=VariantCalledBy,Number=.,Type=String,'
                       'Description="variant callers that called the variant",Source="caller ",Version="0.1">\n')
        meta = [line for line in meta if not line.startswith("##INFO=<ID=VariantCalledBy,")]
        meta.append(declaration)
        for key, description, datatype, enabled in (
            ("GT", "Genotype", "String", primary_name == "ST"),
            ("AF", "Allele Frequency", "Float", primary_name in {"ST", "VS"}),
        ):
            if enabled and not any(line.startswith(f"##FORMAT=<ID={key},") for line in meta):
                meta.append(f'##FORMAT=<ID={key},Number=1,Type={datatype},Description="{description}">\n')
        info_schema, format_schema = {}, {}
        for line in meta:
            if match := VCF_FIELD.match(line):
                kind, key, count, datatype = match.groups()
                if kind == "INFO":
                    info_schema[key] = count, datatype
                else:
                    format_schema[key] = datatype
        output = stack.enter_context(confirmed.open("w", encoding="utf-8"))
        single_output = stack.enter_context(single.open("w", encoding="utf-8"))
        for stream in (output, single_output):
            stream.writelines((*meta, columns))
        names = (primary_name, *confirming)
        count = 0
        for row, supporting in _consensus_rows(inputs, contigs):
            fields = {} if row[7] == "." else dict(
                (key, value if equal else None) for key, equal, value in
                (field.partition("=") for field in row[7].split(";")))
            fields["VariantCalledBy"] = ",".join(names[index] for index in (0, *supporting))
            if supporting and primary_name in {"VS", "ST"}:
                _convert_primary(row, samples, primary_name, normal, fields)
            # The reference consensus writer takes the first token of a
            # Number=1 INFO value. Mutect2's AS_SB_TABLE contains commas
            # despite its scalar String declaration.
            for key, value in fields.items():
                if value is not None and key in info_schema:
                    cardinality, datatype = info_schema[key]
                    if cardinality == "1":
                        value = value.partition(",")[0]
                    fields[key] = _vcf_compatibility_value(value, datatype)
            formats = row[8].split(":")
            for index, sample in enumerate(row[9:], 9):
                row[index] = ":".join(_vcf_compatibility_value(value, format_schema[key])
                                      if key in format_schema else value
                                      for key, value in zip(formats, sample.split(":")))
            row[7] = ";".join(key if value is None else f"{key}={value}" for key, value in fields.items())
            (output if supporting else single_output).write("\t".join(row) + "\n")
            count += bool(supporting)
        return count


def consensus(args: argparse.Namespace) -> None:
    if len(args.confirming) != len(args.confirming_names):
        raise ValueError("Each confirming VCF must have a caller name")
    count = write_somatic_consensus(
        args.primary, args.primary_name, dict(zip(args.confirming_names, args.confirming, strict=True)),
        args.normal_sample_name, args.out_vcf, args.out_single_vcf,
    )
    print(f"Total confirmed:\t{count}")


def optitype_calls(path: Path | None) -> list[str]:
    if path is None:
        return []
    with path.open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        next(rows, None)
        return ["HLA-" + allele for row in rows for allele in row[1:7] if "*" in allele]


def hlahd_calls(path: Path | None) -> tuple[list[str], list[str]]:
    class_i, class_ii = [], []
    if path is None:
        return class_i, class_ii
    with path.open(newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            for value in row[1:3]:
                if not value.startswith("HLA-") or ":" not in value or "*" not in value:
                    continue
                full_locus = value.partition("*")[0]
                allele = ":".join(value.split(":")[:2])
                if full_locus in CLASS_I:
                    class_i.append(allele)
                elif full_locus not in HLA_HD_CLASS_I:
                    class_ii.append(allele.removeprefix("HLA-") if len(full_locus) > 5 else allele)
    return class_i, class_ii


def _merge_hla_calls(dna: list[str], rna: list[str]) -> list[str]:
    observed, expressed = defaultdict(list), defaultdict(list)
    for table, calls in ((observed, dna), (expressed, rna)):
        for allele in calls:
            table[allele.partition("*")[0]].append(allele)

    resolved = []
    for locus in dict.fromkeys((*observed, *expressed)):
        wes, transcript = observed[locus], expressed[locus]
        homozygous = len(wes) == 1 or (len(wes) > 1 and wes[0] == wes[1])
        resolved.extend(transcript if not wes or (homozygous and wes[0] in transcript) else wes)
    return resolved


def merge_optitype(dna: list[str], rna: list[str]) -> list[str]:
    return _merge_hla_calls([allele for allele in dna if allele.partition("*")[0] in CLASS_I],
                            [allele for allele in rna if allele.partition("*")[0] in CLASS_I])


def resolved_hla(reference: Path, *, dna: Path | None = None, rna: Path | None = None,
                 dna_hd: Path | None = None, rna_hd: Path | None = None, custom_path: Path | None = None,
                 force_dna: bool = False, force_rna: bool = False) -> list[str]:
    custom = custom_path.read_text().splitlines() if custom_path else []
    if custom_path and not (dna or dna_hd):
        calls = custom
    elif force_dna or force_rna:
        opti, hlahd = (dna, dna_hd) if force_dna else (rna, rna_hd)
        class_i, class_ii = hlahd_calls(hlahd)
        calls = (optitype_calls(opti) if opti else class_i) + class_ii
    else:
        hd_class_i, class_ii = hlahd_calls(dna_hd)
        class_i = optitype_calls(dna) if dna else hd_class_i
        _, rna_ii = hlahd_calls(rna_hd)
        calls = (merge_optitype(class_i, optitype_calls(rna))
                 + _merge_hla_calls(class_ii, rna_ii) + custom)
    supported = {line.strip() for line in reference.read_text().splitlines()}
    return sorted({call.strip() for call in calls} & supported)


def resolve_hla(args: argparse.Namespace) -> None:
    for allele in resolved_hla(args.ref_hlas, dna=args.opti_out, rna=args.opti_out_RNA,
                               dna_hd=args.hlahd_out, rna_hd=args.hlahd_out_RNA, custom_path=args.custom,
                               force_dna=args.force_DNA, force_rna=args.force_RNA):
        print(allele)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    tasks = parser.add_subparsers(dest="task", required=True)
    variants = tasks.add_parser("consensus")
    for field in ("primary", "out_vcf", "out_single_vcf"):
        variants.add_argument(f"--{field}", type=Path, required=True)
    variants.add_argument("--primary_name", required=True)
    variants.add_argument("--normal_sample_name", required=True)
    variants.add_argument("--confirming", type=Path, nargs="*", required=True)
    variants.add_argument("--confirming_names", nargs="*", required=True)
    hla = tasks.add_parser("resolve-hla")
    for field in ("opti_out", "opti_out_RNA", "hlahd_out", "hlahd_out_RNA", "custom", "ref_hlas"):
        hla.add_argument(f"--{field}", type=Path, required=(field == "ref_hlas"))
    hla.add_argument("--force_DNA", action="store_true")
    hla.add_argument("--force_RNA", action="store_true")
    args = parser.parse_args()
    if args.task == "consensus":
        consensus(args)
    else:
        resolve_hla(args)


if __name__ == "__main__":
    main()
