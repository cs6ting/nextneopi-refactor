"""Read-only row lookups for published candidate tables, including repeated keys."""

import csv
from array import array
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from threading import Lock

from .hla_ties import PVAC_FIELDS, candidate_key
from .original_report import OriginalReport

FUSION_FIELDS = ("Fusion", "Breakpoint1", "Breakpoint2", "HLA_Type", "Fusion_Peptide")
INDEX_LOCK = Lock()


def identity_fields(report: OriginalReport, branch: str) -> tuple[str, ...]:
    if branch.startswith("fusion-"):
        return FUSION_FIELDS
    if branch.startswith("mix-"):
        return tuple(report.hla_reports[branch][0]["candidate_fields"])
    return PVAC_FIELDS


def file_version(path: Path) -> tuple:
    info = path.stat()
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def revision(branch: str, *reports: OriginalReport | None) -> str:
    """Invalidate an open page if either table in either run has been replaced."""
    state = [(path, file_version(path)) for report in reports if report
             for path in report.tables.get(branch, {}).values()]
    return sha256(repr(state).encode()).hexdigest()[:24]


def _key(row: dict, fields: tuple[str, ...]) -> bytes | None:
    if not fields or any(name not in row for name in fields):
        return None
    values = candidate_key(row, fields)
    if any(not value.strip() for value in values):
        return None
    # Keep a compact lookup rather than retaining patient records or all score fields.
    return sha256(repr(values).encode()).digest()


def _reader(stream):
    # csv.reader may consume several physical lines for a quoted record. Use byte
    # offsets of complete records so subsequent lookups need only a single seek.
    return csv.reader((line.decode("utf-8") for line in iter(stream.readline, b"")), delimiter="\t", strict=True)


@dataclass
class TableIndex:
    path: Path
    fields: tuple[str, ...]
    header: tuple[str, ...]
    offsets: array
    records: dict[bytes, list[int]]

    def read(self, number: int) -> dict:
        if not 1 <= number <= len(self.offsets):
            raise IndexError("Unknown record")
        with self.path.open("rb") as stream:
            stream.seek(self.offsets[number - 1])
            return dict(zip(self.header, next(_reader(stream)), strict=True))

    def matches(self, row: dict) -> list[int] | None:
        key = _key(row, self.fields)
        if key is None or not set(self.fields).issubset(self.header):
            return None
        return self.records.get(key, [])

    def source(self, number: int | None = None) -> str:
        return self.path.name + (f" · 第 {number} 条" if number is not None else "")


@lru_cache(maxsize=6)
def _index(path: Path, fields: tuple[str, ...], version: tuple) -> TableIndex:
    with path.open("rb") as stream:
        reader = _reader(stream)
        header = next(reader, [])
        if not header:
            raise ValueError("No candidate header")
        header[0] = header[0].removeprefix("\ufeff")
        if "HLA_type" in header and "HLA_Type" not in header:
            header[header.index("HLA_type")] = "HLA_Type"
        if len(set(header)) != len(header):
            raise ValueError("Duplicate candidate columns")
        indices = [header.index(k) for k in fields] if set(fields).issubset(header) else []
        lookup = TableIndex(path, fields, tuple(header), array("Q"), {})
        offset = stream.tell()
        for record in reader:
            if record:
                if len(record) != len(header):
                    raise ValueError("Inconsistent candidate columns")
                lookup.offsets.append(offset)
                if indices:
                    key = _key({k: record[i] for k, i in zip(fields, indices, strict=True)}, fields)
                    if key is not None:
                        lookup.records.setdefault(key, []).append(len(lookup.offsets))
            offset = stream.tell()
    if version != file_version(path):
        raise ValueError("Table changed during indexing")
    return lookup


def tables_for(report: OriginalReport, branch: str) -> dict[str, TableIndex]:
    paths = report.tables.get(branch, {})
    if not paths:
        return {}
    fields = identity_fields(report, branch)
    # Avoid simultaneous cold scans of the same large TSV by several HTTP threads.
    with INDEX_LOCK:
        return {kind: _index(path, fields, file_version(path)) for kind, path in paths.items()}


def membership(tables: dict[str, TableIndex], row: dict, kind: str) -> tuple[str, dict]:
    hits = {name: table.matches(row) for name, table in tables.items()}
    all_rows, kept = hits.get("all"), hits.get("filtered")
    if kind == "filtered":
        return "retained", hits
    if not all_rows or kept is None:
        return "unknown", hits
    if not kept:
        return "excluded", hits
    if len(kept) != len(all_rows):
        return "ambiguous", hits
    return "retained", hits
