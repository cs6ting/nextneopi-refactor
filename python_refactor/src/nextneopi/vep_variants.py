"""Match VCF alleles against the indexed Ensembl VEP known-variant data."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import ExitStack
from functools import lru_cache
from gzip import open as gzip_open
from itertools import accumulate
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory

from pysam import TabixFile, tabix_index

from .coding_sequence import COMPLEMENT
from .transcript_consequences import _core_chrom, _vcf_anchor_length
from .vep_cache import _VARIANT_TILE


_FREQUENCIES = (
    "AF", "AFR", "AMR", "EAS", "EUR", "SAS", "gnomADe",
    *(f"gnomADe_{pop}" for pop in ("AFR", "AMR", "ASJ", "EAS", "FIN", "MID", "NFE", "REMAINING", "SAS")),
    "gnomADg",
    *(f"gnomADg_{pop}" for pop in ("AFR", "AMI", "AMR", "ASJ", "EAS", "FIN", "MID", "NFE", "REMAINING", "SAS")),
)
_PREFIX_RANK = {"rs": 1, "cm": 2, "ci": 2, "cd": 2, "co": 3}
KNOWN_VARIANT_COLUMNS = ("Existing_variation", *(key if key == "AF" else key + "_AF" for key in _FREQUENCIES),
                         "MAX_AF", "MAX_AF_POPS", "CLIN_SIG", "SOMATIC", "PHENO", "PUBMED")


def _minimal_forms(position: int, ref: str, alt: str):
    reference, alternate = ("" if allele == "-" else allele for allele in (ref, alt))
    forms = set()
    for left_first in (True, False):
        start, first, second = position, reference, alternate
        for from_left in (left_first, not left_first):
            if from_left:
                while first and second and first[0] == second[0]:
                    first, second = first[1:], second[1:]
                    start += 1
            else:
                while first and second and first[-1] == second[-1]:
                    first, second = first[:-1], second[:-1]
        forms.add((start, first, second))
    return forms


def _frequencies(fields, allele):
    cache_alleles = fields["allele_string"].split("/")
    for key in _FREQUENCIES:
        raw = fields.get(key, ".")
        if raw == "." or allele is None:
            continue
        values = dict(value.split(":", 1) for value in raw.split(","))
        if key == "AF":
            values = {base: f"{float(value):.4f}" for base, value in values.items()}
            if allele not in values and len(cache_alleles) == 2 and len(values) == 1 and allele in cache_alleles:
                values[allele] = format(1 - float(next(iter(values.values()))), ".15g")
        if allele in values:
            yield key, values[allele]


def _summarize(matches, alternate):
    matches.sort(key=lambda pair: (pair[0]["somatic"] == "1",
                                   _PREFIX_RANK.get(pair[0]["variation_name"][:2].lower(), 100)))
    result = {}
    clinical = []
    allele_clinical = []
    specific_clinical = False
    seen_frequencies = defaultdict(list)
    maximum = 0.0
    maximum_text = "0"
    max_pops = []
    for fields, matched_allele in matches:
        if fields["clin_sig_allele"] != ".":
            specific_clinical = True
            values = [value for item in fields["clin_sig_allele"].split(";")
                      for base, _, value in (item.partition(":"),) if base == alternate]
            if values:
                allele_clinical.append(",".join(values))
        if fields["clin_sig"] != "." and not specific_clinical:
            clinical.extend(fields["clin_sig"].split(","))
        for group, frequency in _frequencies(fields, matched_allele):
            if frequency not in seen_frequencies[group]:
                seen_frequencies[group].append(frequency)
            if group in {"AF", "gnomADe", "gnomADg"}:
                continue
            value = float(frequency)
            if value > maximum:
                maximum, maximum_text = value, frequency
                max_pops = []
            if value == maximum:
                max_pops.append(group)
    if matches:
        result["Existing_variation"] = ",".join(fields["variation_name"] for fields, _ in matches)
    if allele_clinical:
        result["CLIN_SIG"] = ";".join(dict.fromkeys(allele_clinical))
    elif clinical:
        result["CLIN_SIG"] = ",".join(clinical)
    pubmed = [fields["pubmed"] for fields, _ in matches if fields["pubmed"] != "."]
    if pubmed:
        result["PUBMED"] = ",".join(pubmed)
    for label, field in (("SOMATIC", "somatic"), ("PHENO", "phenotype_or_disease")):
        flags = ["1" if row[field] not in (".", "0", "") else "0" for row, _ in matches]
        if "1" in flags:
            result[label] = ",".join(flags)
    for group, values in seen_frequencies.items():
        result[group if group == "AF" else group + "_AF"] = ",".join(values)
    if max_pops:
        result["MAX_AF"] = maximum_text
        result["MAX_AF_POPS"] = ",".join(max_pops)
    return result


class ExistingVariantCache:
    def __init__(self, root: Path):
        self.root = root
        with (root / "info.txt").open(encoding="utf-8") as stream:
            layout = next((line.rstrip("\n").split("\t", 1)[1]
                           for line in stream if line.startswith("variation_cols\t")), None)
        if layout is None:
            raise ValueError(f"No variation_cols entry in {root / 'info.txt'}")
        self.columns = layout.split(",")
        self.start_column = self.columns.index("start")
        self.end_column = self.columns.index("end")
        self.handles = {}
        self.raw_tiles = {}
        self._stack = ExitStack()
        self._raw_tile = lru_cache(maxsize=3)(self._read_raw_tile)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._raw_tile.cache_clear()
        return self._stack.__exit__(*exc)

    def _read_raw_tile(self, path):
        rows = []
        with gzip_open(path, "rt", encoding="utf-8") as stream:
            for line in stream:
                if line.startswith("#") or not line.strip():
                    continue
                raw = line.rstrip("\r\n")
                fields = raw.split("\t")
                if len(fields) != len(self.columns) or not fields[self.start_column].isdigit():
                    raise ValueError(f"Invalid variant cache record in {path}")
                start = int(fields[self.start_column])
                stop = fields[self.end_column]
                rows.append((start, max(start, int(stop)) if stop.isdigit() else start, raw))
        rows.sort(key=lambda row: row[0])
        return rows, tuple(row[0] for row in rows), tuple(accumulate((row[1] for row in rows), max))

    def _index_flat_chromosome(self, source):
        chrom_column = next((self.columns.index(name) for name in ("chr", "chromosome", "seq_region_name")
                              if name in self.columns), None)
        if chrom_column is None:
            raise ValueError(f"No chromosome field in cache layout for {source}")
        working = Path(self._stack.enter_context(TemporaryDirectory(prefix="vep-variants-")))
        flat = working / "variants.tsv"
        with gzip_open(source, "rb") as incoming, flat.open("wb") as output:
            copyfileobj(incoming, output)
        packed = tabix_index(str(flat), seq_col=chrom_column, start_col=self.start_column,
                             end_col=self.end_column, csi=True, meta_char="#")
        return self._stack.enter_context(TabixFile(packed, index=f"{packed}.csi"))

    def _region(self, chrom, start, stop):
        if chrom not in self.handles:
            aliases = (chrom, "chrM") if chrom == "MT" else (chrom, f"chr{chrom}")
            directory = next((self.root / name for name in aliases if (self.root / name).is_dir()), None)
            self.handles[chrom] = None
            if directory is not None:
                source = directory / "all_vars.gz"
                index = next((Path(f"{source}{suffix}") for suffix in (".csi", ".tbi")
                              if Path(f"{source}{suffix}").is_file()), None)
                if source.is_file() and index is not None:
                    self.handles[chrom] = self._stack.enter_context(TabixFile(str(source), index=str(index)))
                else:
                    indexed = []
                    for path in directory.iterdir():
                        if (match := _VARIANT_TILE.fullmatch(path.name)) and path.is_file():
                            indexed.append((int(match[1]), int(match[2]), path))
                    self.raw_tiles[chrom] = sorted(indexed)
                    if not indexed and source.is_file():
                        self.handles[chrom] = self._index_flat_chromosome(source)
        table = self.handles[chrom]
        if table is not None:
            name = chrom if chrom in table.contigs else next(
                (name for name in table.contigs if _core_chrom(name) == chrom), None)
            if name is not None:
                yield from table.fetch(name, max(0, start - 2), max(start, stop) + 1)
            return
        left, right = max(1, start - 1), max(start, stop) + 1
        seen = set()
        for first, last, path in self.raw_tiles.get(chrom, ()):
            if first > right:
                break
            if last < left:
                continue
            rows, starts, ends = self._raw_tile(path)
            for _, end, record in rows[bisect_left(ends, left):bisect_right(starts, right)]:
                if end >= left and record not in seen:
                    seen.add(record)
                    yield record

    def annotate(self, chrom: str, start: int, reference: str, alternatives: list[str]):
        end = start + len(reference) - 1
        anchor = _vcf_anchor_length(reference, alternatives)
        start += anchor
        reference = reference[anchor:]
        variants = {alt[anchor:] or "-": [] for alt in alternatives if alt != "*"}
        query = {alt: _minimal_forms(start, reference, alt) for alt in variants}
        for line in self._region(_core_chrom(chrom), start, end):
            fields = dict(zip(self.columns, line.split("\t"), strict=True))
            if fields["failed"] not in (".", "0", ""):
                continue
            alleles = fields["allele_string"].split("/")
            cache_start = int(fields["start"])
            if len(alleles) < 2:
                cache_end = cache_start if fields["end"] == "." else int(fields["end"])
                if (start, end) == (cache_start, cache_end):
                    for matches in variants.values():
                        matches.append((fields, None))
                continue
            oriented = ([allele.translate(COMPLEMENT)[::-1] for allele in alleles]
                        if fields["strand"] == "-1" else alleles)
            seen_alternates = set()
            for base, original in zip(oriented[1:], alleles[1:], strict=True):
                forms = _minimal_forms(cache_start, oriented[0], base)
                for alternate, matches in variants.items():
                    if alternate not in seen_alternates and forms.intersection(query[alternate]):
                        matches.append((fields, original))
                        seen_alternates.add(alternate)
                        break
        return {alternate: _summarize(matches, alternate) for alternate, matches in variants.items()}
