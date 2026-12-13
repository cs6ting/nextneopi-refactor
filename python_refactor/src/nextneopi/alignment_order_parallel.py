"""Merge query-name BAM runs concurrently over nonoverlapping name ranges."""

from bisect import bisect_left
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from heapq import merge
from itertools import islice
from multiprocessing import get_context
from pathlib import Path

from pysam import AlignmentFile

from .alignment_coverage import BGZF_EOF
from .alignment_order import _record_key, _write_records


_INDEX_INTERVAL = 16_384


def _index_run(path: Path):
    entries = []
    with AlignmentFile(str(path), "rb", check_sq=False) as source:
        records = source.fetch(until_eof=True)
        while True:
            offset = source.tell()
            record = next(records, None)
            if record is None:
                break
            entries.append((record.query_name, offset))
            deque(islice(records, _INDEX_INTERVAL - 1), maxlen=0)
    return path, entries


def _range(source, start, stop):
    for record in source.fetch(until_eof=True):
        name = record.query_name
        if stop is not None and name >= stop:
            break
        if start is None or name >= start:
            yield record


def _merge_range(job):
    output, start, stop, runs, header = job
    with ExitStack() as stack:
        sources = []
        for path, entries in runs:
            source = stack.enter_context(AlignmentFile(str(path), "rb", check_sq=False))
            if start is not None:
                # Seek before the first occurrence of the boundary name. A
                # template can straddle an index entry or appear in several runs.
                previous = bisect_left(entries, start, key=lambda entry: entry[0]) - 1
                if previous >= 0:
                    source.seek(entries[previous][1])
            sources.append(_range(source, start, stop))
        _write_records(output, merge(*sources, key=_record_key), header, 1, 6)
    with AlignmentFile(str(output), "rb", check_sq=False) as source:
        return output, source.tell()


def _copy_bgzf_blocks(path, start, output):
    with path.open("rb") as source:
        source.seek(start)
        remaining = path.stat().st_size - start - len(BGZF_EOF)
        if remaining < 0:
            raise OSError(f"Truncated BAM part: {path}")
        while remaining:
            block = source.read(min(remaining, 4 * 1024**2))
            if not block:
                raise OSError(f"Truncated BAM part: {path}")
            output.write(block)
            remaining -= len(block)
        if source.read() != BGZF_EOF:
            raise OSError(f"Invalid BAM part terminator: {path}")


def merge_queryname_runs(runs: list[Path], output: Path, header: dict, workers: int, *,
                         temporary: Path | None = None) -> bool:
    """Return false when the output must use the ordinary record merge."""
    workspace = temporary if temporary is not None else output.parent
    copied = True
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        indexed = list(pool.map(_index_run, runs))
        names = sorted(name for _, entries in indexed for name, _ in entries)
        partitions = 4 * workers
        if len(names) < partitions:
            return False
        boundaries = sorted({names[i * len(names) // partitions] for i in range(1, partitions)})
        if len(boundaries) < workers:
            return False
        cuts = [None, *boundaries, None]
        parts = [workspace / f"query-range-{i}.bam" for i in range(len(cuts) - 1)]
        jobs = ((path, start, stop, indexed, header) for path, start, stop in zip(parts, cuts, cuts[1:]))
        header_path = workspace / "query-header.bam"
        _write_records(header_path, (), header, 1, 6)
        with output.open("wb") as destination:
            _copy_bgzf_blocks(header_path, 0, destination)
            for part, offset in pool.map(_merge_range, jobs):
                # The record portion can be copied independently when the
                # writer flushes its header into a separate BGZF block.
                if offset & 0xFFFF:
                    copied = False
                    break
                _copy_bgzf_blocks(part, offset >> 16, destination)
                part.unlink()
            if copied:
                destination.write(BGZF_EOF)
    if not copied:
        for part in parts:
            part.unlink(missing_ok=True)
    header_path.unlink()
    return copied
