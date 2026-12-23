"""Transfer bam-readcount evidence into the tumor RNA fields of a VCF."""

from dataclasses import dataclass
from gzip import open as gzip_open
from pathlib import Path
from tempfile import TemporaryDirectory


_FORMATS = {
    "RDP": ("1", "Integer", "RNA Read depth"),
    "RAD": ("R", "Integer", "RNA Allelic depths for the ref and alt alleles in the order listed"),
    "RADF": ("R", "Integer", "RNA Allelic depths on the forward strand (high-quality bases)"),
    "RADR": ("R", "Integer", "RNA Allelic depths on the reverse strand (high-quality bases)"),
    "RAF": ("A", "Float", "RNA Variant-allele frequency for the alt alleles"),
}
_ZERO = (0, 0, 0)
_VCF_ESCAPES = {"%": "%25", ":": "%3A", ";": "%3B", "=": "%3D", ",": "%2C",
                "\r": "%0D", "\n": "%0A", "\t": "%09"}
_VCF_TRANSLATION = str.maketrans(_VCF_ESCAPES)


def rna_count_sites(source: Path, sample: str) -> dict[str, dict[str, set[int]]]:
    """Collect unique RNA evidence sites in first-seen contig order."""
    import pysam

    sites: dict[str, dict[str, set[int]]] = {"snv": {}, "indel": {}}
    with pysam.VariantFile(str(source)) as variants:
        if sample not in variants.header.samples:
            raise ValueError(f"{source}: missing RNA sample {sample}")
        for variant in variants:
            # Preserve the helper's treatment of the trailing cyvcf2 phase
            # boolean as allele 1 when a genotype was phased.
            call = variant.samples[sample]
            genotype = list(call.get("GT") or ())
            if call.phased and variant.alts:
                genotype.append(1)
            alternate = min((variant.alleles[i] for i in genotype if i is not None and i > 0), default="")
            ref = variant.ref
            pos = variant.pos
            kind = "snv"
            if len(ref) > 1 or len(alternate) > 1:
                if len(ref) == len(alternate) or (len(ref) > 1 and len(alternate) > 1):
                    continue
                if len(ref) > len(alternate):
                    pos += 1
                kind = "indel"
            sites[kind].setdefault(variant.contig, set()).add(pos)
    return sites


def _float_tokens(value):
    return ",".join(token if token == "." else str(float(token)) for token in value.split(","))


def _normalize_csq(info, float_info=()):
    # VAtools' VCF writer percent-escapes reserved characters in each
    # consequence independently. Preserve the commas between consequences.
    entries = info.split(";")
    for i, entry in enumerate(entries):
        key, separator, tokens = entry.partition("=")
        if separator and key in float_info:
            entries[i] = key + "=" + _float_tokens(tokens)
        elif entry.startswith("CSQ="):
            values = entry[4:].split(",")
            for j, value in enumerate(values):
                for char, escape in _VCF_ESCAPES.items():
                    value = value.replace(escape, char)
                values[j] = value.translate(_VCF_TRANSLATION)
            entries[i] = "CSQ=" + ",".join(values)
    return ";".join(entries)


@dataclass
class ReadCounts:
    depth: int
    alleles: dict[str, tuple[int, int, int]] | None


def _load_counts(path: Path):
    loci = {}
    with path.open() as stream:
        for number, line in enumerate(stream, 1):
            try:
                contig, pos, ref, depth, *entries = line.rstrip("\r\n").split("\t")
                alleles = {}
                for item in entries:
                    fields = item.split(":")
                    alleles[fields[0].upper()] = tuple(int(fields[i]) for i in (1, 5, 6))
                key = contig, int(pos), ref.upper()
                current = ReadCounts(int(depth), alleles)
                if key not in loci:
                    loci[key] = current
                elif loci[key] is not None and loci[key] != current:
                    loci[key] = ReadCounts(current.depth, None) if loci[key].depth == current.depth else None
            except (IndexError, ValueError) as error:
                raise ValueError(f"{path}:{number}: invalid bam-readcount row") from error
    return loci


def _count_key(pos, ref, alt):
    if len(ref) == len(alt):
        return pos, ref, alt
    original_ref = ref
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    if len(original_ref) > 1:
        return pos + 1, original_ref[1], "-" + ref
    return pos, original_ref, "+" + alt


def _evidence(fields, counts, kind):
    contig, pos, _, ref, alternatives = fields[:5]
    alts = alternatives.split(",")
    if not all(allele and set(allele) <= set("ACGTN") for allele in (ref, *alts)):
        return {}
    if kind == "snv":
        if len(ref) != 1 or any(len(alt) != 1 for alt in alts):
            return {}
    elif any((len(ref) == 1) == (len(alt) == 1) for alt in alts):
        return {}

    keys = [_count_key(int(pos), ref, alt) for alt in alts]
    position, base, _ = keys[0]
    first = counts.get((contig, position, base), ReadCounts(0, {}))
    if first is None:
        return {}
    output = {"RDP": str(first.depth)}
    if first.alleles is None:
        return output
    reference = first.alleles.get(base, _ZERO)
    alternative = []
    for position, base, allele in keys:
        evidence = counts.get((contig, position, base))
        alternative.append(evidence.alleles.get(allele, _ZERO) if evidence and evidence.alleles is not None else _ZERO)
    output["RAF"] = ",".join(str(round(counts[0] / first.depth, 5)) if first.depth and counts[0] else "0"
                            for counts in alternative)
    output["RAD"] = ",".join(str(counts[0]) for counts in (reference, *alternative))
    if (contig, *keys[0][:2]) in counts:
        output["RADF"] = ",".join(str(counts[1]) for counts in (reference, *alternative))
        output["RADR"] = ",".join(str(counts[2]) for counts in (reference, *alternative))
    return output


def annotate_rna_readcounts(source: Path, readcounts: Path, sample: str, kind: str, output: Path) -> None:
    """Add depth, counts and frequencies for one VCF sample."""
    if kind not in ("snv", "indel"):
        raise ValueError(f"Unknown RNA read-count mode: {kind}")
    counts = _load_counts(readcounts)
    open_vcf = gzip_open if source.suffix == ".gz" else open
    with TemporaryDirectory(prefix=".rna-readcounts-", dir=output.parent) as temporary:
        staged = Path(temporary) / output.name
        with open_vcf(source, "rt", encoding="utf-8") as stream, staged.open("w", encoding="utf-8") as target:
            sample_index = None
            float_info = set()
            for line in stream:
                if line.startswith("##INFO=<ID=") and ",Type=Float," in line:
                    float_info.add(line.split(",", 1)[0].removeprefix("##INFO=<ID="))
                if line.startswith("##FORMAT=<ID=") and line.split(",", 1)[0].removeprefix("##FORMAT=<ID=") in _FORMATS:
                    continue
                if line.startswith("#CHROM\t"):
                    columns = line.rstrip("\r\n").split("\t")
                    if sample not in columns[9:]:
                        raise ValueError(f"{source}: missing RNA sample {sample}")
                    sample_index = columns.index(sample, 9)
                    for key, (number, kind_name, description) in _FORMATS.items():
                        target.write(f'##FORMAT=<ID={key},Number={number},Type={kind_name},Description="{description}">\n')
                elif not line.startswith("#"):
                    if sample_index is None:
                        raise ValueError(f"{source}: missing VCF sample header")
                    fields = line.rstrip("\r\n").split("\t")
                    fields[7] = _normalize_csq(fields[7], float_info)
                    # VAtools parses its previous pass as typed VCF fields. The
                    # newly computed frequency is written directly on this pass.
                    previous = fields[8].split(":")
                    if "RAF" in previous:
                        offset = previous.index("RAF")
                        for index in range(9, len(fields)):
                            tokens = fields[index].split(":")
                            if len(tokens) > offset:
                                tokens[offset] = _float_tokens(tokens[offset])
                                fields[index] = ":".join(tokens)
                    annotations = _evidence(fields, counts, kind)
                    if annotations:
                        updated = list(dict.fromkeys([*previous, *annotations]))
                        fields[8] = ":".join(updated)
                        for index in range(9, len(fields)):
                            values = dict(zip(previous, fields[index].split(":")))
                            if index == sample_index:
                                values.update(annotations)
                            fields[index] = ":".join(values.get(key, ".") for key in updated)
                    line = "\t".join(fields) + "\n"
                target.write(line)
            if sample_index is None:
                raise ValueError(f"{source}: missing VCF sample header")
        staged.replace(output)
