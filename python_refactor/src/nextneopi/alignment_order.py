"""Write aligned reads in the query-name order used by Picard's BAM merger."""

from contextlib import ExitStack
from errno import EXDEV
from heapq import merge
from itertools import islice
from pathlib import Path
import re
from shutil import copyfile
import subprocess
from tempfile import TemporaryDirectory

import pysam


_MERGE_FAN_IN = 128
_PARALLEL_MERGE_MIN_RECORDS = 20_000_000
_RECORD_BUDGET = 1_024
_ORDER_FLAGS = int(pysam.FPAIRED | pysam.FREAD1 | pysam.FREAD2 | pysam.FREVERSE |
                   pysam.FSECONDARY | pysam.FSUPPLEMENTARY)
_FLAG_ORDER = tuple(
    (not flag & pysam.FPAIRED,
     int(bool(flag & pysam.FREAD2) and not flag & pysam.FREAD1),
     bool(flag & pysam.FREVERSE),
     bool(flag & pysam.FSECONDARY),
     bool(flag & pysam.FSUPPLEMENTARY))
    for flag in range(_ORDER_FLAGS + 1)
)


# A BAM QNAME cannot contain NUL. The terminator keeps a name before any
# longer name with that prefix. Generate ranks from the Picard flag order.
_FLAG_RANKS = {flags: rank for rank, flags in enumerate(sorted(set(_FLAG_ORDER)))}
_FLAG_SUFFIX = tuple("\0" + chr(_FLAG_RANKS[flags]) for flags in _FLAG_ORDER)


def _no_hit_key(read: pysam.AlignedSegment) -> str:
    """Compact key for the internal BWA writer, which never produces HI."""
    return read.query_name + _FLAG_SUFFIX[read.flag & _ORDER_FLAGS]


def _record_key(read: pysam.AlignedSegment) -> tuple:
    hit = read.get_tag("HI") if read.has_tag("HI") else None
    return read.query_name, _FLAG_ORDER[read.flag & _ORDER_FLAGS], hit is None, hit or 0


def alignment_order(read: pysam.AlignedSegment) -> tuple:
    _, flags, missing_hit, hit = _record_key(read)
    return (*flags, missing_hit, hit)


def _records_per_run(memory: str) -> int:
    match = re.fullmatch(r"([1-9][0-9]*)([KMG]?)", memory.upper())
    if match is None:
        raise ValueError(f"Invalid BAM sort memory: {memory}")
    quantity, unit = match.groups()
    shift = {"": 0, "K": 10, "M": 20, "G": 30}[unit]
    return max(1, (int(quantity) << shift) // _RECORD_BUDGET)


def _sorted_records(paths: list[Path]):
    with ExitStack() as stack:
        sources = [stack.enter_context(pysam.AlignmentFile(str(path), "rb", check_sq=False)) for path in paths]
        yield from merge(*sources, key=_record_key)


def _write_records(path: Path, records, header: dict, threads: int, compression: int) -> None:
    with pysam.AlignmentFile(str(path), "wb", header=header, threads=threads,
                             format_options=[f"level={compression}".encode("ascii")]) as destination:
        for read in records:
            destination.write(read)


def _publish_sort(staged: Path, output: Path) -> None:
    try:
        staged.replace(output)
    except OSError as error:
        if error.errno != EXDEV:
            raise
        with TemporaryDirectory(prefix=".aligned-", dir=output.parent) as directory:
            local = Path(directory) / output.name
            copyfile(staged, local)
            local.replace(output)


def merge_queryname_bams(runs: list[Path], output: Path, temporary: Path, threads: int) -> None:
    """Publish sorted runs, retaining input run order for equal comparison keys."""
    if len(runs) == 1:
        _publish_sort(runs[0], output)
        return
    with pysam.AlignmentFile(str(runs[0]), "rb") as source:
        header = source.header.to_dict()
    with TemporaryDirectory(prefix=".aligned-", dir=output.parent) as folder:
        staged = Path(folder) / output.name
        runs = _merge_levels(runs, temporary, header, threads, discard_inputs=False)
        _write_records(staged, _sorted_records(runs), header, threads, 6)
        _publish_sort(staged, output)


def sort_alignments(source: Path, output: Path, temporary: Path, memory: str, threads: int, *,
                    record_program: bool = True) -> None:
    """Spill stable Picard-order runs and merge them into one query-name BAM."""
    with pysam.AlignmentFile(str(source), "rb", check_sq=False, threads=threads) as reader:
        write_queryname_bam(reader.fetch(until_eof=True), reader.header.to_dict(), output, temporary,
                            memory, threads, record_program=record_program)


def _merge_levels(runs, workspace, header, threads, *, discard_inputs=True):
    level = 0
    while len(runs) > _MERGE_FAN_IN:
        level += 1
        next_runs = []
        for start in range(0, len(runs), _MERGE_FAN_IN):
            group = runs[start:start + _MERGE_FAN_IN]
            path = workspace / f"merged-{level}-{start}.bam"
            _write_records(path, _sorted_records(group), header, threads, 1)
            next_runs.append(path)
            if discard_inputs or level > 1:
                for old in group:
                    old.unlink()
        runs = next_runs
    return runs


def write_queryname_bam(reads, header: dict, output: Path, temporary: Path, memory: str, threads: int, *,
                        record_program: bool = True, parallel_merge: bool = False, direct_output: bool = False,
                        no_hit_indices: bool = False) -> None:
    """Sort a stream of BAM records and publish the query-name-ordered result."""
    sort_key = _no_hit_key if no_hit_indices else _record_key
    capacity = _records_per_run(memory)
    with TemporaryDirectory(prefix="query-order-", dir=temporary) as directory, ExitStack() as publication:
        fields = header.setdefault("HD", {})
        fields.setdefault("VN", "1.6")
        fields["SO"] = "queryname"
        fields.pop("SS", None)
        if record_program:
            programs = header.setdefault("PG", [])
            sort_program = {"ID": "nextneopi.sort-alignments", "PN": "nextneopi"}
            if programs:
                sort_program["PP"] = programs[-1]["ID"]
            programs.append(sort_program)
        workspace = Path(directory)
        staged = workspace / "sorted.bam"
        if direct_output and workspace.stat().st_dev != output.parent.stat().st_dev:
            folder = publication.enter_context(TemporaryDirectory(prefix=".aligned-", dir=output.parent))
            staged = Path(folder) / output.name
        records = list(islice(reads, capacity))
        if len(records) < capacity:
            records.sort(key=sort_key)
            _write_records(staged, records, header, threads, 6)
        else:
            runs = []
            record_count = 0
            while records:
                record_count += len(records)
                records.sort(key=sort_key)
                path = workspace / f"run-{len(runs)}.bam"
                _write_records(path, records, header, threads, 1)
                runs.append(path)
                records.clear()
                records = list(islice(reads, capacity))
            runs = _merge_levels(runs, workspace, header, threads)
            merged = False
            if parallel_merge and len(runs) > 1 and threads >= 8 and record_count >= _PARALLEL_MERGE_MIN_RECORDS:
                from .alignment_order_parallel import merge_queryname_runs

                merged = merge_queryname_runs(runs, staged, header, workers=8, temporary=workspace)
            if not merged:
                _write_records(staged, _sorted_records(runs), header, threads, 6)
        _publish_sort(staged, output)


def capture_aligned_bam(command: list[str], output: Path, temporary: Path, memory: str, threads: int) -> None:
    """Read the aligner's SAM stream and publish a query-name-sorted BAM."""
    with TemporaryDirectory(prefix="alignment-", dir=temporary) as directory:
        scratch = Path(directory)
        raw = scratch / "unsorted.bam"
        with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
            try:
                with (pysam.AlignmentFile(process.stdout, "r") as source,
                      pysam.AlignmentFile(str(raw), "wb", template=source, threads=threads) as target):
                    for read in source.fetch(until_eof=True):
                        target.write(read)
            except BaseException:
                process.kill()
                raise
            status = process.wait()
            if status:
                raise subprocess.CalledProcessError(status, command)
        sort_alignments(raw, output, scratch, memory, threads)
