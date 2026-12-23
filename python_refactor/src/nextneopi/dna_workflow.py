"""Native Python workflow for paired-tumor DNA alignment and recalibration."""

import argparse
from dataclasses import asdict, dataclass
from functools import partial
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from shutil import which
import subprocess
import sys
from typing import Callable, TYPE_CHECKING

from .task_graph import ArtifactTask, execute_artifacts, file_stamp, write_status

if TYPE_CHECKING:
    from .upstream_inputs import InputBatch


DNA_ROLES = ("tumor_DNA", "normal_DNA")
SAMPLE_STATUS_SUFFIX = "_dna_preparation.json"
CORE_TASKS = ("make_ubam", "align", "merge_alignment", "mark_duplicates", "gather_tables", "gather_bams")
DEFAULT_MERGE_ENGINE = "python-most-distant"
MERGE_ENGINES = (DEFAULT_MERGE_ENGINE, "picard")
DEFAULT_ALIGNMENT_ENGINE = "python"
ALIGNMENT_ENGINES = ("bwa", "python", "python-cuda")
BWA_SEED_ENGINES = ("auto", "python", "rust")
DEFAULT_COORDINATE_ORDER_ENGINE = "python"
MARK_SOURCES = ("dna_native.py", "native_duplicates.py", "markdup.cpp", "packed_spill.py")
BWA_SOURCES = ("bwa_native.py", "bwa_batch_parallel.py", "bwa_seeds.py", "bwa_chaining.py", "bwa_extension.py",
               "bwa_regions.py", "bwa_primary.py", "bwa_pairing.py", "bwa_records.py", "bwa_gpu.py",
               "bwa_gpu_kernels.py", "bwa_striped_simd.py", "alignment_order_parallel.py", "bwa_rust.py",
               "bwa_seed_stage.rs", "bwa_mate_sw.rs", "bwa_pair_stage.rs", "bwa_region_stage.rs")


class DNAToolFailed(RuntimeError):
    def __init__(self, returncode: int, log: Path):
        self.returncode = returncode
        super().__init__(f"Tool task exited with {returncode}: {log}")


@dataclass(frozen=True)
class Tools:
    threads: int
    memory: int
    fastqc: bool
    max_records: str = "4194304"
    merge_records: str = "10485760"
    hash_size: str = "1048576"
    overflow_size: str = "1000000"
    buffer_size: str = "1024"
    use_upstream_limits: bool = False
    merge_engine: str = DEFAULT_MERGE_ENGINE
    alignment_engine: str = DEFAULT_ALIGNMENT_ENGINE
    bwa_batch_bases: int | None = None
    bwa_temp_dir: str | None = None
    coordinate_order_engine: str = DEFAULT_COORDINATE_ORDER_ENGINE
    bqsr_temp_dir: str | None = None
    bqsr_gather_engine: str = "python"
    markdup_temp_dir: str | None = None
    ubam_temp_dir: str | None = None
    bwa_seed_engine: str = "auto"
    merge_workers: int = 1
    bwa_batch_cpu_sets: tuple[str, ...] = ()


@dataclass(frozen=True)
class Reference:
    fasta: Path
    intervals: tuple[Path, ...]
    known_sites: tuple[Path, ...]

    def files(self) -> tuple[Path, ...]:
        from .bwa_seeds import packed_index_prefix

        if not self.intervals or not self.known_sites:
            raise ValueError("Specify the prepared scatter intervals and the known-site VCFs")
        index_prefix = packed_index_prefix(self.fasta)
        alt = Path(f"{index_prefix}.alt")
        suffixes = (".amb", ".ann", ".bwt", ".pac", ".sa")
        sequence = (self.fasta, Path(str(self.fasta) + ".fai"), self.fasta.with_suffix(".dict"),
                    *(Path(f"{index_prefix}{suffix}") for suffix in suffixes), *((alt,) if alt.is_file() else ()))
        site_indexes = tuple(Path(str(path) + (".tbi" if path.suffix == ".gz" else ".idx")) for path in self.known_sites)
        return (*sequence, *self.intervals, *self.known_sites, *site_indexes)


def record_command(log: Path, arguments: list[str], cwd: Path) -> None:
    cwd.mkdir(parents=True, exist_ok=True)
    with log.open("wb") as stream:
        stream.write((json.dumps(arguments, ensure_ascii=False) + "\n").encode())
        stream.flush()
        environment = os.environ.copy()
        if arguments[:3] == [sys.executable, "-m", "nextneopi.dna_steps"]:
            package_root = str(Path(__file__).resolve().parent.parent)
            environment["PYTHONPATH"] = os.pathsep.join(filter(None, (package_root, environment.get("PYTHONPATH"))))
        try:
            subprocess.run(arguments, cwd=cwd, env=environment, stdout=stream, stderr=subprocess.STDOUT, check=True)
        except subprocess.CalledProcessError as error:
            raise DNAToolFailed(error.returncode, log) from error


def build_sample_tasks(
    stem: str, first: Path, second: Path | None, reference: Reference, sample_dir: Path, published: Path, tools: Tools,
    tasks: dict[str, ArtifactTask], parents: tuple[str, ...] = (),
    runner: Callable[[Path, list[str], Path], None] | None = None,
) -> None:
    if min(tools.threads, tools.memory) < 1:
        raise ValueError("Threads and task memory must be positive")
    if tools.merge_engine not in MERGE_ENGINES:
        raise ValueError(f"Unknown alignment merge engine: {tools.merge_engine}")
    if type(tools.merge_workers) is not int or tools.merge_workers < 1:
        raise ValueError("BAM merge workers must be a positive integer")
    if tools.merge_workers > 1 and tools.merge_engine != DEFAULT_MERGE_ENGINE:
        raise ValueError("Parallel BAM merging requires the python-most-distant engine")
    if tools.alignment_engine not in ALIGNMENT_ENGINES:
        raise ValueError(f"Unknown alignment engine: {tools.alignment_engine}")
    if tools.bwa_seed_engine not in BWA_SEED_ENGINES or (tools.bwa_seed_engine != "auto" and tools.alignment_engine != "python"):
        raise ValueError("Set the CPU seed engine to auto, python or rust with the Python BWA alignment engine")
    if tools.bwa_batch_bases is not None and (type(tools.bwa_batch_bases) is not int or tools.bwa_batch_bases < 1):
        raise ValueError("The BWA batch size must be a positive number of bases")
    if tools.bwa_batch_cpu_sets and (
        tools.alignment_engine != "python" or tools.bwa_batch_bases is None
        or not isinstance(tools.bwa_batch_cpu_sets, (list, tuple))
        or len(tools.bwa_batch_cpu_sets) < 2 or any(not isinstance(item, str) for item in tools.bwa_batch_cpu_sets)
    ):
        raise ValueError("Provide at least two BWA batch CPU sets with the CPU alignment engine and a fixed batch size")
    if tools.coordinate_order_engine not in ("samtools", "python"):
        raise ValueError(f"Unknown coordinate ordering engine: {tools.coordinate_order_engine}")
    if tools.bqsr_gather_engine not in ("samtools", "python"):
        raise ValueError(f"Unknown BAM gather engine: {tools.bqsr_gather_engine}")
    shards = sorted(reference.intervals, key=lambda path: path.name)
    if not shards or len({path.name for path in shards}) != len(shards):
        raise ValueError("Provide one or more interval shards with unique basenames")

    def run(name, parents, products, stage, *arguments, local=False):
        directory = sample_dir / name
        command = [sys.executable, "-m", "nextneopi.dna_steps", stage, *(str(value) for value in arguments)]
        execute = record_command if local else runner or record_command
        tasks[f"{stem}/{name}"] = ArtifactTask(
            tuple(f"{stem}/{parent}" for parent in parents), tuple(products),
            partial(execute, directory / "task.log", command, directory),
        )

    reads = ("--r1", first, "--r2", second) if second is not None else ("--r1", first)
    if tools.fastqc:
        originals = (first, second) if second is not None else (first,)
        qc_dir = published / "QC" / "fastqc"
        source_names = [f"{stem}_R{end}" for end in range(1, len(originals) + 1)]
        qc_outputs = tuple(path for name in source_names for path in (
            qc_dir / "zips" / f"{name}_fastqc.zip", qc_dir / f"{name}_fastqc.html",
        ))
        local_qc = sample_dir / "fastqc"

        def fastqc(files=originals, labels=source_names, cwd=local_qc, destination=qc_dir):
            from .fastq_quality import write_fastqc

            cwd.mkdir(parents=True, exist_ok=True)
            for source, name in zip(files, labels, strict=True):
                link = cwd / (name + (".fastq.gz" if source.suffix == ".gz" else ".fastq"))
                link.unlink(missing_ok=True)
                link.symlink_to(source)
                write_fastqc(link, destination / "zips" / f"{name}_fastqc.zip", destination / f"{name}_fastqc.html")

        tasks[f"{stem}/fastqc"] = ArtifactTask(tuple(f"{stem}/{p}" for p in parents), qc_outputs, fastqc)

    group = stem.removesuffix("_DNA")
    def tool_args(threads: int, memory: int = tools.memory, *, temporary: Path | None = None) -> tuple:
        return ("--memory", memory, "--threads", threads, "--tmp", temporary or sample_dir / "tmp")

    def original_threads(limit: int) -> int:
        return min(tools.threads, limit) if tools.use_upstream_limits else tools.threads

    sequence = ("--reference", reference.fasta)
    ubam = published / "01_preprocessing" / f"{stem}_unaligned.bam"
    align_dir = published / "02_alignments"
    aligned = align_dir / f"{stem}_aligned.bam"
    merged = align_dir / f"{stem}_aligned_uBAM_merged.bam"
    marked = align_dir / f"{stem}_aligned_sort_mkdp.bam"
    ubam_tmp = Path(tools.ubam_temp_dir).expanduser().resolve() if tools.ubam_temp_dir else None
    run("make_ubam", parents, (ubam,), "make-ubam", *tool_args(original_threads(2), temporary=ubam_tmp),
        *reads, "--group", group,
        "--max-records", tools.max_records,
        "--output", ubam)
    native_alignment = tools.alignment_engine in ("python", "python-cuda")
    alignment_choice = ("--alignment-engine", tools.alignment_engine)
    if native_alignment and tools.bwa_batch_bases is not None:
        alignment_choice += ("--batch-bases", tools.bwa_batch_bases)
    if tools.bwa_batch_cpu_sets:
        alignment_choice += ("--batch-cpu-sets", *tools.bwa_batch_cpu_sets)
    if tools.bwa_seed_engine != "auto":
        alignment_choice += ("--bwa-seed-engine", tools.bwa_seed_engine)
    alignment_tmp = Path(tools.bwa_temp_dir).expanduser().resolve() if native_alignment and tools.bwa_temp_dir else None
    run("align", parents, (aligned,), "align", *tool_args(tools.threads, temporary=alignment_tmp), *reads,
        "--group", group, *sequence, "--output", aligned, *alignment_choice, local=native_alignment)
    run("merge_alignment", ("make_ubam", "align"), (merged,), "merge-alignment", *tool_args(original_threads(1)), *sequence,
        "--paired", "true" if second else "false", "--aligned", aligned, "--unaligned", ubam,
        "--max-records", tools.merge_records, "--output", merged, "--merge-engine", tools.merge_engine,
        "--merge-workers", tools.merge_workers, local=tools.merge_workers > 1 and tools.merge_engine == DEFAULT_MERGE_ENGINE)
    coordinate_choice = ("--coordinate-order-engine", tools.coordinate_order_engine)
    markdup_tmp = Path(tools.markdup_temp_dir).expanduser().resolve() if tools.markdup_temp_dir else None
    run("mark_duplicates", ("merge_alignment",), (marked, marked.with_suffix(".bai")), "mark-duplicates",
        *tool_args(original_threads(4), temporary=markdup_tmp), *sequence, "--input", merged, "--max-records", tools.max_records,
        "--hash-size", tools.hash_size, "--overflow-size", tools.overflow_size, "--buffer-size", tools.buffer_size,
        "--output", marked, *coordinate_choice)

    table_steps, tables, apply_steps, bams = [], [], [], []
    bqsr_dir = published / "03_baserecalibration"
    bqsr = bqsr_dir / f"{stem}_bqsr.table"
    recal_memory = min(tools.memory, 8) if tools.use_upstream_limits else tools.memory
    recal_tmp = Path(tools.bqsr_temp_dir).expanduser().resolve() if tools.bqsr_temp_dir else sample_dir / "tmp"
    for interval in shards:
        name = interval.name
        table_step, apply_step = f"recalibration_{name}", f"apply_{name}"
        shard_dir = sample_dir / "shards"
        # Previous checkpoints contain GATK-generated reports under the old name.
        table = shard_dir / f"{stem}_{name}_python_bqsr.table"
        bam = shard_dir / f"{stem}_{name}_recal4.bam"
        recal_args = ("--memory", recal_memory, "--tmp", recal_tmp, "--input", marked,
                      *sequence, "--intervals", interval)
        run(table_step, ("mark_duplicates",), (table,), "recalibration-table", *recal_args,
            "--known-sites", *reference.known_sites, "--output", table, local=True)
        run(apply_step, ("gather_tables",), (bam, bam.with_suffix(".bai")), "apply-recalibration",
            *recal_args, "--table", bqsr, "--output", bam, local=True)
        table_steps.append(table_step)
        tables.append(table)
        apply_steps.append(apply_step)
        bams.append(bam)
    run("gather_tables", table_steps, (bqsr,), "gather-recalibration-tables",
        "--output", bqsr, "--inputs", *tables, local=True)
    final = bqsr_dir / f"{stem}_recalibrated.bam"
    gather_memory = min(tools.memory, 16) if tools.use_upstream_limits else tools.memory
    run("gather_bams", apply_steps, (final, final.with_suffix(".bam.bai")), "gather-recalibrated-bams",
        *tool_args(original_threads(8), gather_memory, temporary=recal_tmp), "--max-records", tools.max_records, "--output", final,
        "--coordinate-order-engine", tools.bqsr_gather_engine, "--inputs", *bams, local=True)


def build_tasks(batch: "InputBatch", reference: Reference, output: Path, tools: Tools) -> dict[str, ArtifactTask]:
    if batch.container != "fastq":
        raise ValueError("The native DNA preparation graph starts with FASTQ reads")
    tasks = {}
    for case in batch.cases:
        for role in DNA_ROLES:
            lanes = [lane for lane in case.lanes if lane.role == role]
            if not lanes:
                raise ValueError(f"Case {case.name} is missing {role}")
            stem = f"{case.name}_{role}"
            sample_dir = output / "work" / case.name / role
            published = output / "results" / "analyses" / case.name
            first, second = lanes[0].first, lanes[0].second
            parents = ()
            if len(lanes) > 1:
                parents = ("merge_lanes",)
                first = sample_dir / "reads_R1.fastq.gz"
                second = sample_dir / "reads_R2.fastq.gz" if second else None
                end_groups = [(tuple(lane.first for lane in lanes), first)]
                if second is not None:
                    end_groups.append((tuple(lane.second for lane in lanes if lane.second), second))

                def materialize(groups=tuple(end_groups)):
                    from .upstream_inputs import merge_reads

                    for files, target in groups:
                        merge_reads(list(files), target)

                tasks[f"{stem}/merge_lanes"] = ArtifactTask((), tuple(target for _, target in end_groups), materialize)
            build_sample_tasks(stem, first, second, reference, sample_dir, published, tools, tasks, parents)
    return tasks


def sample_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--case", required=True)
    parser.add_argument("--role", required=True, choices=DNA_ROLES)
    parser.add_argument("--reads", type=Path, nargs="+", required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--intervals", type=Path, nargs="+", required=True)
    parser.add_argument("--known-sites", type=Path, nargs="+", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--memory", type=int, required=True)
    parser.add_argument("--max-records", required=True)
    parser.add_argument("--merge-records", required=True)
    parser.add_argument("--merge-workers", type=int, default=1)
    parser.add_argument("--hash-size", required=True)
    parser.add_argument("--overflow-size", required=True)
    parser.add_argument("--buffer-size", required=True)
    parser.add_argument("--alignment-engine", choices=ALIGNMENT_ENGINES, default=DEFAULT_ALIGNMENT_ENGINE)
    parser.add_argument("--bwa-batch-bases", type=int)
    parser.add_argument("--bwa-batch-cpu-sets", nargs="+", default=())
    parser.add_argument("--bwa-seed-engine", choices=BWA_SEED_ENGINES, default="auto")
    parser.add_argument("--bwa-temp-dir")
    parser.add_argument("--ubam-temp-dir")
    parser.add_argument("--markdup-temp-dir")
    parser.add_argument("--coordinate-order-engine", choices=("samtools", "python"), default=DEFAULT_COORDINATE_ORDER_ENGINE)
    parser.add_argument("--bqsr-temp-dir")
    parser.add_argument("--bqsr-gather-engine", choices=("samtools", "python"), default="python")
    parser.add_argument("--output", type=Path, default=Path("."))


def launch_sample(args: argparse.Namespace) -> dict:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", args.case) or not 1 <= len(args.reads) <= 2:
        raise ValueError("Provide a valid sample name and one or two prepared FASTQ files")
    # Keep each staged symlink's basename so sidecar indexes stay beside its input.
    first = args.reads[0].absolute()
    second = args.reads[1].absolute() if len(args.reads) == 2 else None
    reference = Reference(args.reference.absolute(), tuple(path.absolute() for path in args.intervals),
                          tuple(path.absolute() for path in args.known_sites))
    output = args.output.resolve()
    stem = f"{args.case}_{args.role}"
    work = output / "dna-work" / stem
    tools = Tools(args.threads, args.memory, False, args.max_records, args.merge_records,
                  args.hash_size, args.overflow_size, args.buffer_size, use_upstream_limits=True,
                  merge_workers=getattr(args, "merge_workers", 1),
                  alignment_engine=getattr(args, "alignment_engine", DEFAULT_ALIGNMENT_ENGINE),
                  bwa_batch_bases=getattr(args, "bwa_batch_bases", None),
                  bwa_batch_cpu_sets=tuple(getattr(args, "bwa_batch_cpu_sets", ())),
                  bwa_seed_engine=getattr(args, "bwa_seed_engine", "auto"),
                  bwa_temp_dir=getattr(args, "bwa_temp_dir", None),
                  ubam_temp_dir=getattr(args, "ubam_temp_dir", None),
                  markdup_temp_dir=getattr(args, "markdup_temp_dir", None),
                  coordinate_order_engine=getattr(args, "coordinate_order_engine", DEFAULT_COORDINATE_ORDER_ENGINE),
                  bqsr_temp_dir=getattr(args, "bqsr_temp_dir", None),
                  bqsr_gather_engine=getattr(args, "bqsr_gather_engine", "python"))
    tasks = {}
    build_sample_tasks(stem, first, second, reference, work, output, tools, tasks)
    inputs = (*reference.files(), first, *((second,) if second else ()))
    identity = {"options": asdict(tools), "inputs": {str(path): file_stamp(path) for path in inputs},
                "tools": executable_stamps(tools),
                "implementation": source_hashes(("dna_workflow.py", "dna_steps.py", "unaligned_bam.py", "alignment_tags.py", "duplicate_marking.py", "sambamba_order.py", *MARK_SOURCES,
                                                 "alignment_merge.py", "alignment_order.py", "bqsr.py", "bqsr_estimate.py",
                                                 "bqsr_gather.py", "coordinate_order.py", "task_graph.py", *BWA_SOURCES))}
    result = execute_artifacts(tasks, work / "execution.json", identity=identity)
    receipt = {"case": args.case, "role": args.role, "state": result["state"],
               "intervals": sorted(path.name for path in reference.intervals),
               "tasks": {name.removeprefix(stem + "/"): record["state"] for name, record in result["tasks"].items()}}
    write_status(output / f"{stem}{SAMPLE_STATUS_SUFFIX}", receipt)
    return receipt


def source_hashes(names: tuple[str, ...]) -> dict[str, str]:
    package = Path(__file__).parent
    return {name: sha256((package / name).read_bytes()).hexdigest() for name in names}


def executable_stamps(tools: Tools) -> dict:
    commands = (*(("bwa",) if tools.alignment_engine == "bwa" else ()),
                *(("gatk",) if tools.merge_engine == "picard" else ()))
    executables = {}
    for command in commands:
        executable = which(command)
        if executable is None:
            raise ValueError(f"Missing author tool: {command}")
        path = Path(executable).resolve()
        executables[command] = {"path": str(path), "stamp": file_stamp(path)}
    return executables


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--assay", choices=("wes", "wgs"), default="wes")
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--intervals", type=Path, nargs="+", required=True)
    parser.add_argument("--known-sites", type=Path, nargs="+", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory", type=int, default=64, help="GiB per task")
    parser.add_argument("--fastqc", action="store_true")
    parser.add_argument("--merge-engine", choices=MERGE_ENGINES, default=DEFAULT_MERGE_ENGINE)
    parser.add_argument("--merge-workers", type=int, default=1)
    parser.add_argument("--alignment-engine", choices=ALIGNMENT_ENGINES)
    parser.add_argument("--bwa-batch-bases", type=int)
    parser.add_argument("--bwa-batch-cpu-sets", nargs="+", default=())
    parser.add_argument("--bwa-seed-engine", choices=BWA_SEED_ENGINES, default="auto")
    parser.add_argument("--bwa-temp-dir")
    parser.add_argument("--ubam-temp-dir")
    parser.add_argument("--markdup-temp-dir")
    parser.add_argument("--coordinate-order-engine", choices=("samtools", "python"))
    parser.add_argument("--bqsr-temp-dir")
    parser.add_argument("--bqsr-gather-engine", choices=("samtools", "python"), default="python")
    parser.add_argument("--plan-only", action="store_true")


def launch(args, batch: "InputBatch") -> dict:
    if args.workers < 1:
        raise ValueError("Indicate at least one worker")
    alignment_engine = getattr(args, "alignment_engine", None) or DEFAULT_ALIGNMENT_ENGINE
    coordinate_engine = getattr(args, "coordinate_order_engine", None) or DEFAULT_COORDINATE_ORDER_ENGINE
    tools = Tools(args.threads, args.memory, args.fastqc, merge_engine=getattr(args, "merge_engine", DEFAULT_MERGE_ENGINE),
                  merge_workers=getattr(args, "merge_workers", 1),
                  alignment_engine=alignment_engine,
                  bwa_batch_bases=getattr(args, "bwa_batch_bases", None),
                  bwa_batch_cpu_sets=tuple(getattr(args, "bwa_batch_cpu_sets", ())),
                  bwa_seed_engine=getattr(args, "bwa_seed_engine", "auto"),
                  bwa_temp_dir=getattr(args, "bwa_temp_dir", None),
                  ubam_temp_dir=getattr(args, "ubam_temp_dir", None),
                  markdup_temp_dir=getattr(args, "markdup_temp_dir", None),
                  coordinate_order_engine=coordinate_engine,
                  bqsr_temp_dir=getattr(args, "bqsr_temp_dir", None),
                  bqsr_gather_engine=getattr(args, "bqsr_gather_engine", "python"))
    reference = Reference(args.reference.resolve(), tuple(path.resolve() for path in args.intervals),
                          tuple(path.resolve() for path in args.known_sites))
    output = args.output.resolve()
    tasks = build_tasks(batch, reference, output, tools)
    paths = set(reference.files())
    paths.update(path for case in batch.cases for lane in case.lanes if lane.role != "tumor_RNA"
                 for path in (lane.first, lane.second) if path is not None)
    for path in paths:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty input: {path}")
    products = {path.resolve() for task in tasks.values() for path in task.outputs}
    if paths & products:
        raise ValueError("Input files must not overlap the output artifacts")
    plan = {name: {"parents": list(task.parents), "outputs": [str(path) for path in task.outputs]}
            for name, task in tasks.items()}
    if args.plan_only:
        return {"state": "PLANNED", "tasks": plan}
    status = output / "dna-preparation.json"
    if output.exists() and not status.is_file() and any(output.iterdir()):
        raise ValueError("Choose a new output directory or a previous native DNA run")
    identity = {"plan": plan, "options": asdict(tools), "tools": executable_stamps(tools), "assay": batch.assay,
                "lanes": [{"case": case.name, "reads": [{"role": lane.role, "r1": str(lane.first),
                            "r2": str(lane.second) if lane.second else None}
                           for lane in case.lanes if lane.role != "tumor_RNA"]} for case in batch.cases],
                "reference": {"fasta": str(reference.fasta), "known_sites": [str(path) for path in reference.known_sites]},
                "inputs": {str(path): file_stamp(path) for path in sorted(paths)},
                "source": source_hashes(("dna_workflow.py", "dna_steps.py", "unaligned_bam.py", "alignment_tags.py", "duplicate_marking.py", "sambamba_order.py", *MARK_SOURCES,
                                         "alignment_merge.py", "alignment_order.py", "bqsr.py", "bqsr_estimate.py",
                                         "bqsr_gather.py", "coordinate_order.py", "fastq_quality.py", "task_graph.py",
                                         "upstream_inputs.py", *BWA_SOURCES))}
    return execute_artifacts(tasks, status, workers=args.workers, identity=identity)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sample_arguments(parser)
    try:
        launch_sample(parser.parse_args())
    except DNAToolFailed as error:
        print(error, file=sys.stderr)
        sys.exit(error.returncode if error.returncode > 0 else 128 - error.returncode)
