"""Filter scored germline variants at truth-set sensitivity thresholds."""

from collections import defaultdict
from gzip import open as gzip_open
from math import isfinite
from pathlib import Path

from .vcf_shards import publish_vcf


def open_vcf(path: Path):
    return (gzip_open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8")


def variant_type(reference: str, alleles: list[str]) -> str | None:
    if not alleles or any(alt == "." or any(token in alt for token in "<>[]") for alt in alleles):
        return None
    if len(reference) == 1 and all(len(alt) == 1 for alt in alleles):
        return "SNP"
    if all(len(alt) != len(reference) for alt in alleles):
        return "INDEL"
    return None


def score_field(info: str, key: str) -> float | None:
    for field in info.split(";"):
        name, _, value = field.partition("=")
        if name == key:
            return float(value)
    return None


def allele_overlap(reference: str, alt: list[str], known_ref: str, known_alt: list[str]) -> bool:
    if reference == known_ref:
        return bool(set(alt).intersection(known_alt))
    common, shorter = (reference, known_ref) if len(reference) >= len(known_ref) else (known_ref, reference)
    if len(reference) == len(known_ref):
        raise ValueError(f"Inconsistent reference alleles: {reference} vs {known_ref}")
    suffix = common[len(shorter):]

    def pad(alleles: list[str]) -> list[str]:
        return [value if value in (".", "*") or any(token in value for token in "<>[]") else value + suffix for value in alleles]

    return bool(set(alt).intersection(pad(known_alt))) if common == reference else bool(set(pad(alt)).intersection(known_alt))


def tranche_label(key: str, category: str, start: float, end: float) -> str:
    return f"{key}_{category}_Tranche_{start:.2f}_{end:.2f}"


def filter_tranches(source: Path, resources: tuple[Path, ...], output: Path, *, key: str,
                    snp: tuple[float, ...], indel: tuple[float, ...], invalidate: bool = True) -> None:
    tranches = {"SNP": sorted(set(snp)), "INDEL": sorted(set(indel))}
    if any(not values or any(not isfinite(v) or not 0 <= v < 100 for v in values) for values in tranches.values()):
        raise ValueError("Each variant type requires at least one tranche in [0, 100)")

    nearby = defaultdict(list)
    has_key = False
    present = set()
    with open_vcf(source) as stream:
        for line in stream:
            if line.startswith("#"):
                has_key |= line.startswith(f"##INFO=<ID={key},")
                continue
            chrom, pos, _, ref, alt, _, _, info, *_ = line.rstrip("\n").split("\t", 8)
            score = score_field(info, key)
            if score is None:
                continue
            alleles = alt.split(",")
            category = variant_type(ref, alleles)
            if category:
                present.add(category)
            nearby[(chrom, pos)].append((ref, alleles, category, score))
    if not has_key or not present:
        raise ValueError(f"{source}: requires scored SNPs or indels with an INFO declaration for {key}")

    matched_scores = {category: [] for category in tranches}
    matched = set()
    for resource in resources:
        with open_vcf(resource) as stream:
            for line in stream:
                if line.startswith("#"):
                    continue
                chrom, pos, _, ref, alt, *_ = line.split("\t", 5)
                locus = (chrom, pos)
                for index, (called_ref, called_alt, category, score) in enumerate(nearby.get(locus, ())):
                    identity = locus, index
                    if identity not in matched and allele_overlap(called_ref, called_alt, ref, alt.split(",")):
                        matched.add(identity)
                        matched_scores[category or "INDEL"].append(score)
    cutoffs = {}
    for category, scores in matched_scores.items():
        if not scores and category in present:
            raise ValueError(f"{source}: no truth resource overlaps for {category}")
        if scores:
            scores.sort(reverse=True)
            cutoffs[category] = [scores[int(level / 100 * (len(scores) - 1))] for level in tranches[category]]

    with publish_vcf(output) as plain, open_vcf(source) as stream, plain.open("w", encoding="utf-8") as target:
        sample_order = []
        for line in stream:
            if line.startswith("##FILTER=") and invalidate:
                continue
            if line.startswith("#CHROM\t"):
                for category, levels in tranches.items():
                    for start, end in zip(levels, (*levels[1:], 100.0), strict=True):
                        label = tranche_label(key, category, start, end)
                        description = f"{category} truth resource sensitivity between {start:.2f} and {end:.2f} for info key {key}"
                        target.write(f'##FILTER=<ID={label},Description="{description}">\n')
                columns = line.rstrip("\n").split("\t")
                sample_order = sorted(range(9, len(columns)), key=columns.__getitem__)
                target.write("\t".join([*columns[:9], *(columns[index] for index in sample_order)]) + "\n")
            elif line.startswith("#"):
                target.write(line)
            else:
                fields = line.rstrip("\n").split("\t")
                filters = [] if invalidate or fields[6] in ("PASS", ".") else fields[6].split(";")
                category = variant_type(fields[3], fields[4].split(","))
                score = score_field(fields[7], key)
                if score is not None and category in cutoffs and score <= cutoffs[category][0]:
                    levels = tranches[category]
                    index = next((i for i, cutoff in enumerate(cutoffs[category]) if score > cutoff), len(levels))
                    filters.append(tranche_label(key, category, levels[index - 1], levels[index] if index < len(levels) else 100.0))
                fields[6] = ";".join(sorted(set(filters))) if filters else "PASS"
                target.write("\t".join([*fields[:9], *(fields[i] for i in sample_order)]) + "\n")
