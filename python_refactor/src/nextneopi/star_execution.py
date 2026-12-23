"""Stream independent STAR read batches and retain their input order for BAM sorting."""

from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait
from contextlib import ExitStack
from errno import EXDEV
from itertools import islice
from multiprocessing import get_context
from multiprocessing.util import Finalize
from pathlib import Path
from tempfile import TemporaryDirectory
from time import time

from pysam import FastxFile, cat

from .coordinate_order import StarSortSample, sort_coordinate_bam
from .star_alignment import StarSuffixIndex, star_sort_limit, write_exact_star_pairs, write_single_star_reads
from .star_chimeric import ChimeraScoring
from .star_junction_output import JunctionCapacity
from .star_paired_input import Read, paired_records
from .star_statistics import MappingProgress, write_mapping_summary


_index: StarSuffixIndex | None = None
_junction_capacity: JunctionCapacity | None = None
_sort_sample: StarSortSample | None = None
_BAM_CAT_FAN_IN = 32


def _open_worker_index(directory: Path, sort_state=None):
    global _index, _junction_capacity, _sort_sample
    resources = ExitStack()
    _index = resources.enter_context(StarSuffixIndex.open(directory))
    _junction_capacity = JunctionCapacity()
    Finalize(None, resources.close, exitpriority=10)
    _sort_sample = None if sort_state is None else StarSortSample(sort_state)
    if _sort_sample is not None:
        # A mapper already idle when another mapper receives EOF will not
        # receive another batch. Flush its private sample on pool shutdown.
        Finalize(None, _sort_sample.publish, exitpriority=11)


def _sort_input_finished():
    # This marker follows the last batch in the executor's work queue.
    # The first available mapper sees EOF before the slowest job finishes.
    _sort_sample.publish(eof=True)


def _write_batch(output, reads, batch, alignment_options):
    if _index is None:
        raise RuntimeError("The STAR worker did not open its suffix index")
    if _paired_profile(reads, alignment_options):
        # This state belongs to the spawned worker, never to a submitted job.
        alignment_options = dict(alignment_options, junction_capacity=_junction_capacity)
    if _sort_sample is not None:
        alignment_options = dict(alignment_options, sort_sample=_sort_sample)
    _write_records(_index, reads, output, alignment_options, records=batch)
    if _sort_sample is not None:
        _sort_sample.batch_finished()
    return output


def _write_records(index, reads, output, options, *, records=None):
    options = dict(options, junction_output=output.with_suffix(".sj"))
    if len(reads) == 2:
        write_exact_star_pairs(index, reads, output, records=records, extend_annotated=True, novel=True,
                               clip_ends=3, max_indel=3, keep_unpaired=True,
                               multimapping=not options["chimeric"], **options)
    else:
        singles = None if records is None else (molecule[0] for molecule in records)
        write_single_star_reads(index, reads[0], output, records=singles, **options)


def _paired_profile(reads, options):
    return (len(reads) == 2 and "chimeric" in options and
            (not options["chimeric"] or getattr(options.get("chim_scoring"), "max_segments", None) == 2))


def _align_batches(index, reads, directory, workers, batch_size, options, *, progress=None, sort_state=None):
    paths = []
    pending = set()
    with ExitStack() as stack:
        if _paired_profile(reads, options):
            molecules = paired_records(stack, reads)
        else:
            sources = [stack.enter_context(FastxFile(str(path), persist=False)) for path in reads]
            molecules = (tuple(Read(read.name, read.sequence, read.quality, read.comment) for read in pair)
                         for pair in zip(*sources, strict=True))
        pool = stack.enter_context(ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                                       initializer=_open_worker_index, initargs=(index, sort_state)))
        while batch := list(islice(molecules, batch_size)):
            output = directory / f"unsorted-{len(paths):07d}.bam"
            paths.append(output)
            pending.add(pool.submit(_write_batch, output, reads, batch, options))
            if len(pending) == 2 * workers:
                ready, pending = wait(pending, return_when=FIRST_COMPLETED)
                for job in ready:
                    path = job.result()
                    if progress is not None:
                        progress.batch(path)
        if not paths:
            output = directory / "unsorted-empty.bam"
            paths.append(output)
            pending.add(pool.submit(_write_batch, output, reads, (), options))
        eof = pool.submit(_sort_input_finished) if sort_state is not None else None
        for job in as_completed(pending):
            path = job.result()
            if progress is not None:
                progress.batch(path)
        if eof is not None:
            eof.result()
    return tuple(paths)


def write_chimeric_bam(index: Path, reads: tuple[Path, ...], output: Path, work: Path, *,
                       threads: int, workers: int, batch_size: int, minimum: int, gap: int, scoring: ChimeraScoring,
                       coordinate_sorted: bool = True):
    options = {"chimeric": True, "keep_unmapped": True, "max_mismatches": 3,
               "chim_segment_min": minimum, "chim_read_gap": gap, "chim_scoring": scoring}
    _write_rna_bam(index, reads, output, work, threads, workers, batch_size, options,
                   coordinate_sorted=coordinate_sorted)


def write_expression_bam(index: Path, reads: tuple[Path, ...], output: Path, work: Path, *,
                         threads: int, workers: int, batch_size: int, samtools_order: bool = False):
    options = {"chimeric": False, "keep_unmapped": False, "max_mismatches": 10}
    _write_rna_bam(index, reads, output, work, threads, workers, batch_size, options,
                   samtools_order=samtools_order)


def _concatenate_bam_shards(sources: tuple[Path, ...], output: Path, scratch: Path) -> None:
    # samtools cat opens every input together. Merge contiguous groups to
    # preserve read order while keeping the descriptor requirement bounded.
    level = 0
    while len(sources) > _BAM_CAT_FAN_IN:
        merged = []
        for first in range(0, len(sources), _BAM_CAT_FAN_IN):
            part = scratch / f"cat-{level}-{first:07d}.bam"
            inputs = sources[first:first + _BAM_CAT_FAN_IN]
            cat("--no-PG", "-o", str(part), *map(str, inputs), catch_stdout=False)
            merged.append(part)
        sources = tuple(merged)
        level += 1
    destination = output.resolve() if output.is_symlink() else output
    # Stage in the destination directory so replacement is atomic even when
    # the alignment scratch directory is on a different filesystem.
    with TemporaryDirectory(prefix=".star-bam-", dir=destination.parent) as staging:
        pending = Path(staging) / "merged.bam"
        cat("--no-PG", "-o", str(pending), *map(str, sources), catch_stdout=False)
        pending.replace(destination)


def _publish_unsorted(unsorted, output, directory):
    if len(unsorted) == 1 and not output.is_symlink():
        try:
            unsorted[0].replace(output)
            return
        except OSError as error:
            if error.errno != EXDEV:
                raise
    try:
        _concatenate_bam_shards(unsorted, output, directory)
    except Exception as exc:
        retained = directory.with_name(f"{directory.name}-retained")
        directory.rename(retained)
        exc.add_note(f"Aligned BAM shards retained in {retained}")
        raise


def _write_rna_bam(index, reads, output, work, threads, workers, batch_size, options, *,
                   coordinate_sorted=True, samtools_order=False):
    started = int(time())
    if len(reads) not in (1, 2) or min(threads, workers, batch_size) < 1:
        raise ValueError("STAR alignment requires one or two FASTQs and positive worker and batch sizes")
    work.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="star-native-", dir=work) as scratch:
        directory = Path(scratch)
        mode = "chimeric" if options.get("chimeric") else "expression"
        paired_summary = _paired_profile(reads, options)
        star_sort = coordinate_sorted and paired_summary and mode == "expression" and not samtools_order
        progress = None
        sort_state = None
        if workers > 1:
            monitor = {}
            if star_sort:
                sort_state = StarSortSample.shared(get_context("spawn"), threads)
                monitor["sort_state"] = sort_state
            if paired_summary:
                progress = MappingProgress(work / f"{mode}.Log.progress.out", int(time()))
                monitor["progress"] = progress
            unsorted = _align_batches(index, reads, directory, workers, batch_size, options, **monitor)
        else:
            bam = directory / "unsorted.bam"
            with StarSuffixIndex.open(index) as suffixes:
                if paired_summary:
                    progress = MappingProgress(work / f"{mode}.Log.progress.out", int(time()))
                    options = dict(options, progress=progress)
                _write_records(suffixes, reads, bam, options)
            unsorted = (bam,)
        if "chimeric" in options:
            from .star_junction_output import write_table
            write_table(index, unsorted, work / f"{mode}.SJ.out.tab")
        if coordinate_sorted:
            # STAR preserves input order at coordinate ties. Sorting its unsorted
            # output with samtools first compares FLAG & 16, then input order.
            limit = star_sort_limit(index) if star_sort else None
            sort_coordinate_bam(unsorted, output, directory, threads, strand_tiebreak=samtools_order,
                                star_sort_ram=limit, star_sample=sort_state)
        else:
            _publish_unsorted(unsorted, output, directory)
        # STAR.cpp emits the last progress line and Log.final.out after sorting.
        # Moving a single unsorted BAM leaves its statistics sidecar in place.
        if progress is not None:
            write_mapping_summary(unsorted, work / f"{mode}.Log.final.out", started,
                                  progress.mapping, progress=progress)
