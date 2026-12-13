"""Sort, filter and index Manta candidate and scored VCF records."""

from dataclasses import dataclass
from gzip import open as gzip_open
from pathlib import Path

from .vcf_shards import publish_vcf


_PLOIDY_HEADER = ('##FILTER=<ID=Ploidy,Description="For DEL & DUP variants, the genotypes of overlapping '
                  'variants (with similar size) are inconsistent with diploid expectation">\n')


@dataclass(frozen=True)
class _Record:
    fields: tuple[str, ...]
    position: int
    end: int
    info: dict[str, str]

    @classmethod
    def parse(cls, line):
        fields = tuple(line.rstrip("\n").split("\t"))
        position = int(fields[1])
        info = {field.partition("=")[0]: field.partition("=")[2] for field in fields[7].split(";")}
        return cls(fields, position, int(info.get("END", position + len(fields[3]) - 1)), info)

    @property
    def contig(self):
        return self.fields[0]

    @property
    def passed(self):
        return self.fields[6] == "PASS"

    @property
    def interval(self):
        return self.contig, self.position, self.end

    def duplicate_locus(self):
        inversion = "INV3" if "INV3" in self.info else "INV5" if "INV5" in self.info else None
        return self.interval, self.fields[3], inversion


def _equivalent(one, other):
    if one.duplicate_locus() != other.duplicate_locus():
        return False
    a, b = one.fields[4], other.fields[4]
    if a == b:
        return True
    if b == "<INS>":
        a, b = b, a
    return a == "<INS>" and not b.startswith("<") and len(b) >= 80


def _best_duplicate(group, removed_mates):
    best = group[0]
    quality = 0.
    passed = assembled = False
    for candidate in group:
        score = float(candidate.fields[5]) if candidate.fields[5] != "." else 0.
        explicit = not candidate.fields[4].startswith("<")
        if ((candidate.passed and not passed) or (candidate.passed == passed and score > quality)
                or (explicit and not assembled)):
            best, quality, passed, assembled = candidate, score, candidate.passed, explicit
    removed_mates.update(candidate.info["MATEID"] for candidate in group
                         if candidate is not best and "MATEID" in candidate.info)
    return best


def _deduplicate(records):
    selected, group = [], []
    removed_mates = set()
    for candidate in records:
        if candidate.fields[2] in removed_mates:
            continue
        if group and not _equivalent(group[-1], candidate):
            selected.append(_best_duplicate(group, removed_mates))
            group.clear()
        group.append(candidate)
    if group:
        selected.append(_best_duplicate(group, removed_mates))
    return [row for row in selected if row.fields[2] not in removed_mates]


def _ploidy_intervals(records):
    pending = []
    for row in records:
        if row.passed and row.info.get("SVTYPE") in ("DEL", "DUP"):
            length = abs(int(row.info["SVLEN"])) if "SVLEN" in row.info else -1
            gt_index = row.fields[8].split(":").index("GT")
            copies = [sum(map(int, sample.split(":")[gt_index].split("/"))) for sample in row.fields[9:]]
            pending.append((row, length, copies))

    consumed = set()
    filtered = set()
    for index, (target, length, copies) in enumerate(pending):
        if index in consumed:
            continue
        group = [target.interval]
        ploidy = list(copies)
        for j in range(index + 1, len(pending)):
            row, other_length, other_copies = pending[j]
            if row.contig != target.contig or row.position >= target.end:
                break
            if j not in consumed and length < other_length * 2 and other_length < length * 2:
                consumed.add(j)
                group.append(row.interval)
                ploidy = [a + b for a, b in zip(ploidy, other_copies, strict=True)]
        if any(total > 2 for total in ploidy):
            filtered.update(group)
    return filtered


def publish_manta_vcfs(sources: tuple[Path, ...], output: Path, mode: str) -> int:
    """Finalize one candidate, diploid, or somatic VCF from Manta-format raw shards."""
    if mode not in ("candidate", "diploid", "somatic") or not sources:
        raise ValueError("Provide raw Manta VCF shards and a valid output mode")
    header = []
    ranks = {}
    records = []
    for shard, path in enumerate(sources):
        opener = gzip_open if path.suffix == ".gz" else open
        with opener(path, "rt") as stream:
            for line in stream:
                if line.startswith("#"):
                    if shard == 0:
                        header.append(line)
                        if line.startswith("##contig=<ID="):
                            contig = line[13:].partition(">")[0].partition(",")[0]
                            ranks.setdefault(contig, len(ranks))
                else:
                    records.append(_Record.parse(line))
    records.sort(key=lambda row: (ranks.get(row.contig, len(ranks)), row.contig, row.position, row.end,
                                  row.fields[3], row.fields[4], row.fields[2]))
    if mode != "candidate":
        records = _deduplicate(records)
    filtered = set()
    if mode == "diploid":
        first_filter = next((i for i, value in enumerate(header) if value.startswith("##FILTER")), None)
        if first_filter is not None:
            header.insert(first_filter, _PLOIDY_HEADER)
        filtered = _ploidy_intervals(records)
    with publish_vcf(output) as plain, plain.open("w") as stream:
        stream.writelines(header)
        for row in records:
            cells = row.fields
            if row.passed and row.interval in filtered and row.info.get("SVTYPE") in ("DEL", "DUP"):
                cells = (*cells[:6], "Ploidy", *cells[7:])
            stream.write("\t".join(cells) + "\n")
    return len(records)
