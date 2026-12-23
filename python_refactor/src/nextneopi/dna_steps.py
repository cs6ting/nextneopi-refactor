"""Python adapters for the pinned nextNEOpi reference and DNA preparation steps."""

import argparse
from gzip import open as gzip_open
from pathlib import Path
import re
from shutil import move
import subprocess
import sys
from tempfile import TemporaryDirectory

from .dna_workflow import (
    ALIGNMENT_ENGINES, BWA_SEED_ENGINES, DEFAULT_ALIGNMENT_ENGINE, DEFAULT_COORDINATE_ORDER_ENGINE, DEFAULT_MERGE_ENGINE,
)


def run_pipe(*commands: list[str]) -> None:
    processes = []
    try:
        for index, command in enumerate(commands):
            previous = processes[-1].stdout if processes else None
            process = subprocess.Popen(command, stdin=previous,
                                       stdout=subprocess.PIPE if index < len(commands) - 1 else None)
            processes.append(process)
            if previous is not None:
                previous.close()
        results = [process.wait() for process in reversed(processes)]
        for command, code in zip(reversed(commands), results):
            if code:
                raise subprocess.CalledProcessError(code, command)
    finally:
        for process in processes:
            if process.stdout is not None:
                process.stdout.close()
            if process.poll() is None:
                process.kill()
            process.wait()


def gatk(*arguments: str, heap: int | None = None, threads: int | None = None) -> list[str]:
    command = ["gatk"]
    if heap is not None:
        options = f"-Xmx{heap}G"
        if threads is not None:
            options += f" -XX:ParallelGCThreads={threads}"
        command.extend(["--java-options", options])
    return [*command, *arguments]


def write_bed_intervals(bed: Path, dictionary: Path, output: Path) -> None:
    """Convert BED coordinates using the reference's contig order."""
    from .genome_intervals import read_sequence_dictionary

    sequence_headers, lengths = read_sequence_dictionary(dictionary)
    sequences = {contig: (rank, length) for rank, (contig, length) in enumerate(lengths.items())}

    intervals = []
    open_bed = gzip_open if bed.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    with open_bed(bed, "rt", encoding="utf-8") as source:
        for number, raw in enumerate(source, start=1):
            line = raw.rstrip("\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = re.split(r"\t| +", line)
            if len(fields) < 2:
                continue
            contig = fields[0]
            try:
                rank, length = sequences[contig]
                start = int(fields[1]) + 1
                end = int(fields[2]) if len(fields) > 2 else start
            except (KeyError, ValueError) as error:
                raise ValueError(f"{bed}:{number}: invalid BED coordinates or unknown contig") from error
            if not 1 <= start <= length or not start - 1 <= end <= length:
                raise ValueError(f"{bed}:{number}: interval outside {contig} or decreasing coordinates")
            if start > end:
                continue
            name = fields[3].replace('"', "") if len(fields) > 3 else ""
            reverse = False
            if len(fields) > 5:
                try:
                    float(fields[4])
                except ValueError:
                    pass  # Picard ignores the remaining optional fields after an invalid score.
                else:
                    reverse = fields[5].lstrip().startswith("-")
            intervals.append((rank, start, end, reverse, name, contig))

    with output.open("w", encoding="utf-8", newline="\n") as target:
        target.write("@HD\tVN:1.6\tSO:coordinate\n")
        target.write("\n".join(sequence_headers) + "\n")
        for _, start, end, reverse, name, contig in sorted(intervals):
            strand = "-" if reverse else "+"
            target.write(f"{contig}\t{start}\t{end}\t{strand}\t{name or '.'}\n")


def bed_to_intervals(args: argparse.Namespace) -> None:
    dictionary = Path(args.dictionary)
    if dictionary.suffix.lower() not in {".dict", ".sam", ".interval_list"}:
        run_pipe(gatk("BedToIntervalList", "-I", args.bed, "-O", args.output, "-SD", args.dictionary, heap=args.memory))
        return
    write_bed_intervals(Path(args.bed), dictionary, Path(args.output))


def prepare_intervals(args: argparse.Namespace) -> None:
    from .genome_intervals import prepare_intervals

    targets = Path(args.wes_intervals) if args.wes_intervals else None
    prepare_intervals(Path(args.reference), Path(args.output), targets, int(args.padding))


def split_intervals(args: argparse.Namespace) -> None:
    from .genome_intervals import split_intervals

    split_intervals(Path(args.reference), Path(args.intervals), int(args.scatter), Path(args.output))


def make_ubam(args: argparse.Namespace) -> None:
    from .unaligned_bam import write_unaligned_bam

    reads = (Path(args.r1), Path(args.r2)) if args.r2 else (Path(args.r1),)
    temporary = Path(args.tmp)
    temporary.mkdir(parents=True, exist_ok=True)
    sort_memory = f"{max((args.memory - 1) // args.threads, 1)}G"
    write_unaligned_bam(reads, Path(args.output), temporary, args.group, args.threads, sort_memory)


def align(args: argparse.Namespace) -> None:
    from .alignment_order import capture_aligned_bam

    temporary = Path(args.tmp)
    temporary.mkdir(parents=True, exist_ok=True)
    group = f"@RG\\tID:{args.group}\\tLB:{args.group}\\tSM:{args.group}\\tPL:ILLUMINA"
    reads = [args.r1] if not args.r2 else [args.r1, args.r2]
    workers = min(args.threads, 8)
    sort_memory = f"{max((args.memory - 8) // workers, 1)}G"
    engine = getattr(args, "alignment_engine", DEFAULT_ALIGNMENT_ENGINE)
    batch_cpu_sets = tuple(getattr(args, "batch_cpu_sets", ()))
    if batch_cpu_sets and engine != "python":
        raise ValueError("BWA batch CPU sets require the Python alignment engine")
    if engine in ("python", "python-cuda"):
        from .bwa_native import write_bwa_bam

        write_bwa_bam(Path(args.reference), tuple(map(Path, reads)), Path(args.output), temporary, args.group,
                      threads=args.threads, sort_memory=sort_memory, batch_bases=getattr(args, "batch_bases", None),
                      use_cuda=engine == "python-cuda", seed_engine=getattr(args, "bwa_seed_engine", "auto"),
                      batch_cpu_sets=batch_cpu_sets)
        return
    command = ["bwa", "mem", "-R", group, "-M", "-t", str(args.threads), "-Y", args.reference, *reads]
    capture_aligned_bam(command, Path(args.output), temporary, sort_memory, workers)


def merge_alignment(args: argparse.Namespace) -> None:
    Path(args.tmp).mkdir(parents=True, exist_ok=True)
    engine = getattr(args, "merge_engine", DEFAULT_MERGE_ENGINE)
    workers = getattr(args, "merge_workers", 1)
    if workers < 1 or (workers > 1 and engine != "python-most-distant"):
        raise ValueError("Parallel BAM merging requires python-most-distant and a positive worker count")
    if engine != "picard":
        from .alignment_merge import merge_parallel_alignments, merge_single_alignments

        if workers > 1:
            merge_parallel_alignments(Path(args.unaligned), Path(args.aligned), Path(args.output), workers=workers,
                                      reference_dictionary=Path(args.reference).with_suffix(".dict"))
            return
        merge_single_alignments(Path(args.unaligned), Path(args.aligned), Path(args.output),
                                threads=args.threads, most_distant=engine == "python-most-distant",
                                reference_dictionary=(Path(args.reference).with_suffix(".dict")
                                                      if engine == "python-most-distant" else None))
        return
    run_pipe(gatk(
        "MergeBamAlignment", "--TMP_DIR", args.tmp, "--VALIDATION_STRINGENCY", "SILENT",
        "--EXPECTED_ORIENTATIONS", "FR", "--ATTRIBUTES_TO_RETAIN", "X0", "--REFERENCE_SEQUENCE", args.reference,
        "--PAIRED_RUN", args.paired, "--SORT_ORDER", "queryname", "--IS_BISULFITE_SEQUENCE", "false",
        "--ALIGNED_READS_ONLY", "false", "--CLIP_ADAPTERS", "false", "--MAX_RECORDS_IN_RAM", args.max_records,
        "--ADD_MATE_CIGAR", "true", "--MAX_INSERTIONS_OR_DELETIONS", "-1", "--PRIMARY_ALIGNMENT_STRATEGY", "MostDistant",
        "--UNMAPPED_READ_STRATEGY", "COPY_TO_TAG", "--ALIGNER_PROPER_PAIR_FLAGS", "true", "--UNMAP_CONTAMINANT_READS", "true",
        "--ALIGNED_BAM", args.aligned, "--UNMAPPED_BAM", args.unaligned, "--OUTPUT", args.output,
        heap=args.memory, threads=args.threads,
    ))


def mark_duplicates(args: argparse.Namespace) -> None:
    import pysam

    from .alignment_tags import annotate_bam
    from .duplicate_marking import mark_bam_duplicates, queryname_duplicate_mask

    Path(args.tmp).mkdir(parents=True, exist_ok=True)
    threads = str(args.threads)
    sort_memory = f"{max((args.memory - 18) // args.threads, 1)}G"
    with TemporaryDirectory(prefix="markdup-", dir=args.tmp) as temporary:
        work = Path(temporary)
        input_bam = Path(args.input)
        marked = work / "marked.bam"
        sorted_bam = work / "sorted.bam"
        use_python = getattr(args, "coordinate_order_engine", DEFAULT_COORDINATE_ORDER_ENGINE) == "python"
        duplicates = None
        # Avoid the compilation and extra buffers on small or memory-limited jobs.
        packed = use_python and args.memory >= 32 and args.threads > 1 and input_bam.stat().st_size >= 64 << 20
        if use_python:
            with pysam.AlignmentFile(input_bam, "rb", check_sq=False, threads=args.threads) as source:
                if source.header.to_dict().get("HD", {}).get("SO") == "queryname":
                    with TemporaryDirectory(prefix=".duplicates-", dir=work) as directory:
                        duplicates = queryname_duplicate_mask(
                            source, Path(directory), packed_threads=args.threads if packed else 0,
                        )
        if duplicates is None:
            mark_bam_duplicates(input_bam, marked, work, args.threads, compression_level=1)
        if use_python:
            from .coordinate_order import sort_coordinate_bam

            source_bam = input_bam if duplicates is not None else marked
            packed_bytes = min(args.memory // 5, 12) << 30 if packed else 0
            sort_coordinate_bam((source_bam,), sorted_bam, work, args.threads, compressed_spill=True,
                                duplicate_mask=duplicates, packed_bytes=packed_bytes)
            del duplicates
        else:
            # The tag stage reads this intermediate once, so light compression is sufficient.
            pysam.sort("-@", threads, "-m", sort_memory, "-O", "BAM", "-l", "1", "-o", str(sorted_bam),
                       str(marked), catch_stdout=False)
        marked.unlink(missing_ok=True)
        output = Path(args.output)
        tagged = Path(temporary) / "tagged.bam"
        annotate_bam(sorted_bam, Path(args.reference), tagged, args.threads)
        sorted_bam.unlink()
        with TemporaryDirectory(prefix=".markdup-", dir=output.parent) as directory:
            staged = Path(directory) / output.name
            move(tagged, staged)
            move(tagged.with_suffix(".bai"), staged.with_suffix(".bai"))
            staged.replace(output)
            staged.with_suffix(".bai").replace(output.with_suffix(".bai"))


def recalibration_table(args: argparse.Namespace) -> None:
    from .bqsr_estimate import estimate_bqsr

    estimate_bqsr(Path(args.input), Path(args.reference), [Path(value) for value in args.known_sites],
                  Path(args.output), Path(args.intervals))


def apply_recalibration(args: argparse.Namespace) -> None:
    from .bqsr import apply_bqsr

    scratch = Path(args.tmp)
    scratch.mkdir(parents=True, exist_ok=True)
    apply_bqsr(Path(args.input), Path(args.output), Path(args.table), Path(args.intervals), scratch=scratch)


def gather_recalibration_tables(args: argparse.Namespace) -> None:
    from .bqsr_gather import gather_reports

    gather_reports([Path(file) for file in args.inputs], Path(args.output))


def gather_recalibrated_bams(args: argparse.Namespace) -> None:
    import pysam

    Path(args.tmp).mkdir(parents=True, exist_ok=True)
    threads = str(args.threads)
    memory = f"{max((args.memory - 4) // args.threads, 1)}G"
    output = Path(args.output)
    with TemporaryDirectory(prefix="gather-", dir=args.tmp) as temporary:
        scratch = Path(temporary)
        with TemporaryDirectory(prefix=".bam-", dir=output.parent) as staging:
            staged = Path(staging) / output.name
            index = Path(str(staged) + ".bai")
            if getattr(args, "coordinate_order_engine", DEFAULT_COORDINATE_ORDER_ENGINE) == "python":
                from .coordinate_order import UnorderedShardError, merge_coordinate_bams, sort_coordinate_bam

                sources = tuple(map(Path, args.inputs))
                try:
                    merge_coordinate_bams(sources, staged, args.threads)
                except UnorderedShardError:
                    sort_coordinate_bam(sources, staged, scratch, args.threads)
            else:
                assembled = str(scratch / "combined.bam")
                # Preserve the shard order before sorting, including duplicate border records.
                pysam.cat("--no-PG", "-o", assembled, *args.inputs, catch_stdout=False)
                pysam.sort("-@", threads, "-m", memory, "-T", str(scratch / "sort"), "-o", str(staged), assembled)
            pysam.index("-@", threads, "-o", str(index), str(staged))
            staged.replace(output)
            index.replace(Path(str(output) + ".bai"))


def prepare_phasing_input(args: argparse.Namespace) -> None:
    tumor_id = args.sample + "_tumor"
    if getattr(args, "phasing_input_engine", "python") == "python":
        from .phasing_input import prepare_phasing_vcf

        prepare_phasing_vcf(Path(args.somatic), Path(args.germline), tumor_id,
                            Path(args.reference).with_suffix(".dict"), Path(args.output))
        return
    Path(args.tmp).mkdir(parents=True, exist_ok=True)
    tumor = f"{args.sample}_tumor.vcf.gz"
    renamed = f"{args.sample}_germline_rename2tumorID.vcf.gz"
    combined = f"{args.sample}_tumor_germline_combined.vcf.gz"
    run_pipe(gatk("SelectVariants", "--tmp-dir", args.tmp, "-R", args.reference,
                  "-V", args.somatic, "--sample-name", tumor_id, "-O", tumor, heap=args.memory))
    run_pipe(gatk("RenameSampleInVcf", "--TMP_DIR", args.tmp, "-I", args.germline,
                  "--NEW_SAMPLE_NAME", tumor_id, "-O", renamed, heap=args.memory, threads=args.threads))
    run_pipe(gatk("MergeVcfs", "--TMP_DIR", args.tmp, "-I", tumor, "-I", renamed, "-O", combined,
                  heap=args.memory, threads=args.threads))
    run_pipe(gatk("SortVcf", "--TMP_DIR", args.tmp, "-I", combined, "-O", args.output,
                  heap=args.memory, threads=args.threads))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    tasks = parser.add_subparsers(dest="task", required=True)
    for handler, required in (
        (bed_to_intervals, ("bed", "dictionary")),
        (prepare_intervals, ("reference", "padding")),
        (split_intervals, ("reference", "tmp", "intervals", "scatter")),
        (make_ubam, ("r1", "group", "tmp", "max-records")),
        (align, ("r1", "group", "reference", "tmp")),
        (merge_alignment, ("aligned", "unaligned", "paired", "reference", "tmp", "max-records")),
        (mark_duplicates, ("input", "reference", "tmp", "max-records", "hash-size", "overflow-size", "buffer-size")),
        (recalibration_table, ("input", "reference", "tmp", "intervals")),
        (apply_recalibration, ("input", "reference", "tmp", "intervals", "table")),
        (gather_recalibration_tables, ()),
        (gather_recalibrated_bams, ("tmp", "max-records")),
        (prepare_phasing_input, ("sample", "somatic", "germline", "reference", "tmp")),
    ):
        task = tasks.add_parser(handler.__name__.replace("_", "-"))
        task.set_defaults(handler=handler)
        task.add_argument("--output", required=True)
        if handler not in (split_intervals, gather_recalibration_tables):
            task.add_argument("--memory", required=True, type=int)
        for argument in required:
            task.add_argument(f"--{argument}", required=True)
        if handler in (make_ubam, align):
            task.add_argument("--r2")
        if handler is align:
            task.add_argument("--alignment-engine", choices=ALIGNMENT_ENGINES, default=DEFAULT_ALIGNMENT_ENGINE)
            task.add_argument("--batch-bases", type=int)
            task.add_argument("--batch-cpu-sets", nargs="+", default=())
            task.add_argument("--bwa-seed-engine", choices=BWA_SEED_ENGINES, default="auto")
        if handler is merge_alignment:
            task.add_argument("--merge-engine", choices=("picard", "python-single-hit", "python-most-distant"),
                              default=DEFAULT_MERGE_ENGINE)
            task.add_argument("--merge-workers", type=int, default=1)
        if handler in (mark_duplicates, gather_recalibrated_bams):
            task.add_argument("--coordinate-order-engine", choices=("samtools", "python"),
                              default=DEFAULT_COORDINATE_ORDER_ENGINE)
        if handler is prepare_phasing_input:
            task.add_argument("--phasing-input-engine", choices=("python", "gatk"), default="python")
        if handler is prepare_intervals:
            task.add_argument("--wes-intervals")
        if handler is recalibration_table:
            task.add_argument("--known-sites", nargs="+", required=True)
        if handler in (gather_recalibration_tables, gather_recalibrated_bams):
            task.add_argument("--inputs", nargs="+", required=True)
        if handler in (make_ubam, align, merge_alignment, mark_duplicates, prepare_phasing_input, gather_recalibrated_bams):
            task.add_argument("--threads", required=True, type=int)
    args = parser.parse_args()
    if getattr(args, "memory", 1) <= 0 or getattr(args, "threads", 1) <= 0:
        parser.error("--memory and --threads must be positive")
    args.handler(args)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        print(error, file=sys.stderr)
        sys.exit(error.returncode if error.returncode > 0 else 128 - error.returncode)
