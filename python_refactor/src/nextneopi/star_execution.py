"""Stream independent STAR read batches and retain their input order for BAM sorting."""

from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait
from contextlib import ExitStack
from dataclasses import dataclass
from errno import EXDEV
from itertools import islice
from multiprocessing import get_context
from multiprocessing.util import Finalize
from pathlib import Path
from tempfile import TemporaryDirectory

from pysam import FastxFile, cat

from .coordinate_order import sort_coordinate_bam
from .star_alignment import StarSuffixIndex, write_exact_star_pairs, write_single_star_reads
from .star_chimeric import ChimeraScoring


@dataclass(frozen=True, slots=True)
class Read:
    name: str
    sequence: str
    quality: str | None
    comment: str | None


_index: StarSuffixIndex | None = None
_BAM_CAT_FAN_IN = 32


def _open_worker_index(directory: Path):
    global _index
    resources = ExitStack()
    _index = resources.enter_context(StarSuffixIndex.open(directory))
    Finalize(None, resources.close, exitpriority=10)


def _write_batch(output, reads, batch, alignment_options):
    if _index is None:
        raise RuntimeError("The STAR worker did not open its suffix index")
    _write_records(_index, reads, output, alignment_options, records=batch)
    return output


def _write_records(index, reads, output, options, *, records=None):
    if len(reads) == 2:
        write_exact_star_pairs(index, reads, output, records=records, extend_annotated=True, novel=True,
                               clip_ends=3, max_indel=3, keep_unpaired=True,
                               multimapping=not options["chimeric"], **options)
    else:
        singles = None if records is None else (molecule[0] for molecule in records)
        write_single_star_reads(index, reads[0], output, records=singles, **options)


def _align_batches(index, reads, directory, workers, batch_size, options):
    paths = []
    pending = set()
    with ExitStack() as stack:
        sources = [stack.enter_context(FastxFile(str(path), persist=False)) for path in reads]
        molecules = (tuple(Read(read.name, read.sequence, read.quality, read.comment) for read in pair)
                     for pair in zip(*sources, strict=True))
        pool = stack.enter_context(ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                                       initializer=_open_worker_index, initargs=(index,)))
        while batch := list(islice(molecules, batch_size)):
            output = directory / f"unsorted-{len(paths):07d}.bam"
            paths.append(output)
            pending.add(pool.submit(_write_batch, output, reads, batch, options))
            if len(pending) == 2 * workers:
                ready, pending = wait(pending, return_when=FIRST_COMPLETED)
                for job in ready:
                    job.result()
        if not paths:
            output = directory / "unsorted-empty.bam"
            paths.append(output)
            pending.add(pool.submit(_write_batch, output, reads, (), options))
        for job in as_completed(pending):
            job.result()
    return tuple(paths)


def write_chimeric_bam(index: Path, reads: tuple[Path, ...], output: Path, work: Path, *,
                       threads: int, workers: int, batch_size: int, minimum: int, gap: int, scoring: ChimeraScoring,
                       coordinate_sorted: bool = True):
    options = {"chimeric": True, "keep_unmapped": True, "max_mismatches": 3,
               "chim_segment_min": minimum, "chim_read_gap": gap, "chim_scoring": scoring}
    _write_rna_bam(index, reads, output, work, threads, workers, batch_size, options,
                   coordinate_sorted=coordinate_sorted)


def write_expression_bam(index: Path, reads: tuple[Path, ...], output: Path, work: Path, *,
                         threads: int, workers: int, batch_size: int):
    options = {"chimeric": False, "keep_unmapped": False, "max_mismatches": 10}
    _write_rna_bam(index, reads, output, work, threads, workers, batch_size, options)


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


def _write_rna_bam(index, reads, output, work, threads, workers, batch_size, options, *, coordinate_sorted=True):
    if len(reads) not in (1, 2) or min(threads, workers, batch_size) < 1:
        raise ValueError("STAR alignment requires one or two FASTQs and positive worker and batch sizes")
    work.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="star-native-", dir=work) as scratch:
        directory = Path(scratch)
        if workers > 1:
            unsorted = _align_batches(index, reads, directory, workers, batch_size, options)
        else:
            bam = directory / "unsorted.bam"
            with StarSuffixIndex.open(index) as suffixes:
                _write_records(suffixes, reads, bam, options)
            unsorted = (bam,)
        if coordinate_sorted:
            sort_coordinate_bam(unsorted, output, directory, threads)
        else:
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
