"""Run complete BWA batches in distinct CPU sets and merge their sorted runs."""

from collections.abc import Iterator
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack
from multiprocessing import get_context
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from pysam import FastxFile

from .alignment_order import _RECORD_BUDGET, _records_per_run, merge_queryname_bams
from .bwa_rust import prepare_rust_library


def _cpu_groups(specifications: tuple[str, ...], threads: int) -> tuple[frozenset[int], ...]:
    if len(specifications) < 2:
        raise ValueError("BWA batch parallelism requires at least two CPU sets")
    if not hasattr(os, "sched_getaffinity"):
        raise ValueError("BWA batch CPU sets require Linux CPU affinity")
    available = os.sched_getaffinity(0)
    assigned: set[int] = set()
    groups = []
    for specification in specifications:
        group: set[int] = set()
        for part in specification.split(","):
            match = re.fullmatch(r"([0-9]+)(?:-([0-9]+))?", part)
            if match is None:
                raise ValueError(f"Invalid BWA CPU set: {specification}")
            first = int(match[1])
            last = int(match[2] or match[1])
            if last < first or last > max(available):
                raise ValueError(f"Unavailable CPU range in BWA CPU set: {part}")
            group.update(range(first, last + 1))
        if not group <= available or group & assigned:
            raise ValueError(f"BWA CPU sets must be available and disjoint: {specification}")
        assigned.update(group)
        groups.append(frozenset(group))
    if len(assigned) != threads:
        raise ValueError(f"BWA CPU sets contain {len(assigned)} CPUs, but --threads is {threads}")
    return tuple(groups)


def _stage_batches(reads: tuple[Path, ...], workspace: Path, bases: int) -> Iterator[tuple[int, Path, tuple[Path, ...]]]:
    with ExitStack() as inputs:
        readers = [inputs.enter_context(FastxFile(str(path), persist=False)) for path in reads]
        molecules = iter(zip(*readers, strict=True))
        offset = 0
        for molecule in molecules:
            directory = workspace / f"batch-{offset:012d}"
            directory.mkdir()
            paths = tuple(directory / f"R{end}.fastx" for end in range(1, len(reads) + 1))
            seen = pairs = 0
            with ExitStack() as outputs:
                writers = [outputs.enter_context(path.open("w", encoding="utf-8")) for path in paths]
                while molecule is not None:
                    for read, destination in zip(molecule, writers, strict=True):
                        destination.write(str(read) + "\n")
                        seen += len(read.sequence)
                    pairs += 1
                    if seen >= bases:
                        break
                    molecule = next(molecules, None)
            yield offset, directory, paths
            offset += pairs


def _pin_group(cpus: frozenset[int]) -> None:
    os.sched_setaffinity(0, cpus)


def _align_chunk(reference, paths, directory, group, threads, sort_memory, batch_bases, seed_engine, offset):
    from .bwa_native import write_bwa_bam

    output = directory / "aligned.bam"
    write_bwa_bam(reference, paths, output, directory, group, threads=threads, sort_memory=sort_memory,
                  batch_bases=batch_bases, seed_engine=seed_engine, _read_offset=offset)
    return output


def write_parallel_batches(reference, reads, output, temporary, group, *, threads, sort_memory,
                           batch_bases, seed_engine, cpu_sets):
    groups = _cpu_groups(cpu_sets, threads)
    rust_library = prepare_rust_library(temporary, seed_engine)
    backend = "rust" if rust_library is not None else "python"
    budget = _records_per_run(sort_memory) * _RECORD_BUDGET
    with TemporaryDirectory(prefix="bwa-batches-", dir=temporary) as directory, ExitStack() as stack:
        workspace = Path(directory)
        executors = [stack.enter_context(ProcessPoolExecutor(
            max_workers=1, mp_context=get_context("spawn"), initializer=_pin_group, initargs=(cpus,)
        )) for cpus in groups]
        available = list(reversed(range(len(groups))))
        active = {}
        outputs = {}

        def collect():
            completed, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in completed:
                lane, offset, inputs = active.pop(future)
                outputs[offset] = future.result()
                for path in inputs:
                    path.unlink()
                available.append(lane)

        batches = _stage_batches(reads, workspace, batch_bases)
        stack.callback(batches.close)
        for offset, batch_directory, paths in batches:
            if not available:
                collect()
            lane = available.pop()
            count = len(groups[lane])
            local_budget = str(max(_RECORD_BUDGET, budget * count // threads))
            if rust_library is not None:
                (batch_directory / rust_library.name).symlink_to(rust_library)
            future = executors[lane].submit(_align_chunk, reference, paths, batch_directory, group,
                                            count, local_budget, batch_bases, backend, offset)
            active[future] = lane, offset, paths
        while active:
            collect()
        if not outputs:
            from .bwa_native import write_bwa_bam

            write_bwa_bam(reference, reads, output, temporary, group, threads=threads, sort_memory=sort_memory,
                          batch_bases=batch_bases, seed_engine=backend)
            return
        merge_queryname_bams([outputs[offset] for offset in sorted(outputs)], output, workspace, min(threads, 8))
