"""Mark duplicate DNA fragments and read pairs on the pipeline's BAM input."""

from contextlib import closing
from itertools import groupby, zip_longest
from pathlib import Path
import sqlite3
from struct import Struct
from tempfile import TemporaryDirectory

import pysam

from .sambamba_order import merge_blocks, sort_block, write_block


_END_KEY = Struct(">iii?")
_SAMBAMBA_BLOCK_BYTES = 2048 << 18
_QUALITY_WEIGHT = bytes(quality if quality >= 15 else 0 for quality in range(256))
_UNMAPPED = int(pysam.FUNMAP)
_NON_PRIMARY = int(pysam.FSECONDARY | pysam.FSUPPLEMENTARY)
_EXCLUDE_FROM_PAIRING = _UNMAPPED | _NON_PRIMARY
_PAIRED = int(pysam.FPAIRED)
_PAIR_STATUS = _PAIRED | int(pysam.FMUNMAP)
_DUPLICATE = int(pysam.FDUP)


def end_position(read: pysam.AlignedSegment) -> tuple[int, int, bool]:
    """Return the reference and the unclipped five-prime coordinate."""
    cigar = read.cigartuples or ()
    reverse = read.is_reverse
    operations = reversed(cigar) if reverse else iter(cigar)
    clipped = 0
    for operation, length in operations:
        if operation not in (4, 5):
            break
        clipped += length
    coordinate = (read.reference_end or read.reference_start) + clipped if reverse else read.reference_start - clipped
    return read.reference_id, coordinate, reverse


def observations(reads: pysam.AlignmentFile):
    groups = {row["ID"]: row.get("LB", "") for row in reads.header.to_dict().get("RG", ())}
    libraries = {name: index for index, name in enumerate(dict.fromkeys(groups.values()))}
    for index, read in enumerate(reads.fetch(until_eof=True)):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        group = read.get_tag("RG") if read.has_tag("RG") else ""
        library = libraries.get(groups.get(group), -1)
        position = end_position(read)
        qualities = read.query_qualities
        score = sum(quality for quality in qualities if quality >= 15) if qualities is not None else 255 * read.query_length
        yield index, read.query_name, group, _END_KEY.pack(library, *position), score, read.is_paired and not read.mate_is_unmapped


def templates(store: sqlite3.Connection):
    mates = store.execute("SELECT name, rg, idx, endpoint, score FROM reads WHERE paired ORDER BY name, rg, idx")
    for _, mates_in_group in groupby(mates, key=lambda row: row[:2]):
        ends = iter(mates_in_group)
        for first, second in zip_longest(ends, ends):
            _, _, i, position, score = first
            if second is None:
                yield i, None, position, None, score, 1
                continue
            _, _, j, other_position, other_score = second
            # A pair and its mate order define the same duplicate key whichever read was first.
            left, right = sorted((position, other_position))
            yield i, j, left, right, score + other_score, 2


def collect_duplicates(store: sqlite3.Connection, source: pysam.AlignmentFile) -> None:
    # The temporary database keeps the main path bounded on deeply sequenced BAMs.
    store.executescript("""
        PRAGMA temp_store=FILE;
        PRAGMA cache_size=-32768;
        PRAGMA journal_mode=OFF;
        PRAGMA synchronous=OFF;
        CREATE TABLE reads (idx INTEGER, name TEXT, rg TEXT, endpoint BLOB, score INTEGER, paired INTEGER);
        CREATE TABLE templates (idx INTEGER, mate INTEGER, a BLOB, b BLOB, score INTEGER, kind INTEGER);
        CREATE TABLE duplicates (idx INTEGER PRIMARY KEY);
    """)
    store.executemany("INSERT INTO reads VALUES (?, ?, ?, ?, ?, ?)", observations(source))
    store.execute("INSERT INTO templates SELECT idx, NULL, endpoint, NULL, score, 0 FROM reads WHERE NOT paired")
    store.executemany("INSERT INTO templates VALUES (?, ?, ?, ?, ?, ?)", templates(store))
    store.executescript("""
        CREATE TABLE occupied (endpoint BLOB PRIMARY KEY) WITHOUT ROWID;
        INSERT OR IGNORE INTO occupied SELECT a FROM templates WHERE kind != 0;
        INSERT OR IGNORE INTO occupied SELECT b FROM templates WHERE kind = 2;
        CREATE TEMP TABLE losing_pairs AS
        SELECT idx, mate FROM (
            SELECT idx, mate, row_number() OVER (PARTITION BY a, b ORDER BY score DESC, mate) AS rank
            FROM templates WHERE kind = 2
        ) WHERE rank > 1;
        INSERT INTO duplicates SELECT idx FROM losing_pairs;
        INSERT INTO duplicates SELECT mate FROM losing_pairs;
        INSERT INTO duplicates
        SELECT idx FROM (
            SELECT idx, a, row_number() OVER (PARTITION BY a ORDER BY score DESC, idx) AS rank
            FROM templates WHERE kind = 0
        ) WHERE rank > 1 OR a IN (SELECT endpoint FROM occupied);
    """)


def queryname_duplicate_mask(source: pysam.AlignmentFile, scratch: Path, *, packed_threads=0) -> bytearray:
    """Match Sambamba's candidate order for a query-name grouped BAM."""
    if packed_threads:
        from .native_duplicates import packed_mask

        result = packed_mask(source, packed_threads, _SAMBAMBA_BLOCK_BYTES)
        if result is not None:
            print("Native queryname duplicate scan", flush=True)
            return result
    by_group = {row["ID"]: row.get("LB", "") for row in source.header.to_dict().get("RG", ())}
    libraries = {name: index + 1 for index, name in enumerate(dict.fromkeys(by_group.values()))}
    group_libraries = {group: libraries[library] for group, library in by_group.items()}
    ref_bits = max(1, (source.nreferences - 1).bit_length())
    coord_bits = 32
    address_bits = ref_bits + coord_bits
    address_mask = (1 << address_bits) - 1
    pairs, singles, late_singles, runs = [], [], [], []
    pair_block = _SAMBAMBA_BLOCK_BYTES // 40
    single_block = _SAMBAMBA_BLOCK_BYTES // 32
    pending = {}
    name = None
    count = 0

    def flush(rows, blocks, kind):
        if rows:
            path = scratch / f"{kind}-{len(blocks)}.bin"
            write_block(rows, path)
            blocks.append(path)
            rows.clear()

    single_runs = []
    for index, read in enumerate(source.fetch(until_eof=True)):
        count = index + 1
        flag = read.flag
        if flag & _EXCLUDE_FROM_PAIRING:
            continue
        ref, coord, reverse = end_position(read)
        if ref < 0:
            continue
        query = read.query_name
        if query != name:
            if pending:
                late_singles.extend((*pending[key], 1) for key in sorted(pending))
                pending.clear()
            name = query
        try:
            group = read.get_tag("RG")
        except KeyError:
            group = ""
        library = group_libraries.get(group, 0)
        endpoint = ((((library << ref_bits) | ref) << coord_bits)
                    | (coord + (1 << (coord_bits - 1)))) << 1 | reverse
        qualities = read.query_qualities
        score = sum(bytes(qualities).translate(_QUALITY_WEIGHT)) if qualities is not None else 255 * read.query_length
        if flag & _PAIR_STATUS != _PAIRED:
            if len(singles) == single_block:
                flush(singles, single_runs, "single")
            singles.append((endpoint, score, index, 0))
            continue
        first = pending.pop(group, None)
        if first is None:
            pending[group] = endpoint, score, index
            continue
        other_end, other_score, other_index = first
        earlier, later = (other_end, endpoint) if other_end <= endpoint else (endpoint, other_end)
        # Sambamba compares the second strand before its reference and coordinate.
        key = (((earlier << 1) | (later & 1)) << address_bits) | ((later >> 1) & address_mask)
        if len(pairs) == pair_block:
            flush(pairs, runs, "pair")
        pairs.append((key, score + other_score, other_index, index))
    late_singles.extend((*pending[group], 1) for group in sorted(pending))
    for record in late_singles:
        if len(singles) == single_block:
            flush(singles, single_runs, "single")
        singles.append(record)
    sort_block(pairs)
    sort_block(singles)

    # Only the endpoints shared with fragments are needed for paired priority.
    occupied = {}
    for endpoint, _, _, pending_pair in merge_blocks(single_runs, singles):
        occupied[endpoint] = occupied.get(endpoint, False) or bool(pending_pair)
    duplicate = bytearray(count)
    for key, rows in groupby(merge_blocks(runs, pairs), key=lambda row: row[0]):
        pair = next(rows)
        for candidate in rows:
            if candidate[1] > pair[1]:
                pair, candidate = candidate, pair
            duplicate[candidate[2]] = duplicate[candidate[3]] = 1
        first = key >> (address_bits + 1)
        library = first >> (address_bits + 1)
        second = ((library << address_bits) | (key & address_mask)) << 1 | (key >> address_bits & 1)
        if first in occupied:
            occupied[first] = True
        if second in occupied:
            occupied[second] = True
    for key, rows in groupby(merge_blocks(single_runs, singles), key=lambda row: row[0]):
        if occupied[key]:
            for _, _, index, pending_pair in rows:
                if not pending_pair:
                    duplicate[index] = 1
        else:
            winner = next(rows)
            for candidate in rows:
                if candidate[1] > winner[1]:
                    winner, candidate = candidate, winner
                duplicate[candidate[2]] = 1
    return duplicate


def mark_bam_duplicates(input_bam: Path, output: Path, scratch: Path, threads: int, *,
                        compression_level: int | None = None) -> None:
    """Preserve BAM record order while setting the duplicate bit on primary records."""
    writer_options = {"threads": threads}
    if compression_level is not None:
        writer_options["format_options"] = [f"level={compression_level}".encode("ascii")]
    with TemporaryDirectory(prefix=".duplicates-", dir=scratch) as temporary:
        directory = Path(temporary)
        with pysam.AlignmentFile(str(input_bam), "rb", check_sq=False, threads=threads) as source:
            if source.header.to_dict().get("HD", {}).get("SO") == "queryname":
                marked = queryname_duplicate_mask(source, directory)
                source.reset()
                with pysam.AlignmentFile(str(output), "wb", template=source, **writer_options) as target:
                    for read, duplicate in zip(source.fetch(until_eof=True), marked, strict=True):
                        flag = read.flag
                        if not flag & _NON_PRIMARY and bool(flag & _DUPLICATE) != duplicate:
                            read.flag = flag ^ _DUPLICATE
                        target.write(read)
                return
        database = directory / "duplicates.sqlite"
        with closing(sqlite3.connect(database)) as store:
            with pysam.AlignmentFile(str(input_bam), "rb", check_sq=False) as source:
                collect_duplicates(store, source)
            losing = (row[0] for row in store.execute("SELECT idx FROM duplicates ORDER BY idx"))
            next_index = next(losing, -1)
            with (pysam.AlignmentFile(str(input_bam), "rb", check_sq=False) as source,
                  pysam.AlignmentFile(str(output), "wb", template=source, **writer_options) as target):
                for index, read in enumerate(source.fetch(until_eof=True)):
                    if not read.is_secondary and not read.is_supplementary:
                        read.is_duplicate = index == next_index
                    if index == next_index:
                        next_index = next(losing, -1)
                    target.write(read)
