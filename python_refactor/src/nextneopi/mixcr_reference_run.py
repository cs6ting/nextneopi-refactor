"""Run the licensed MiXCR reference separately from the independent implementation."""
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
from time import monotonic


def reference_command(executable, role, reads, case, threads, heap_gb):
    if role not in {"tumor_RNA", "tumor_DNA", "normal_DNA"}:
        raise ValueError("Unknown MiXCR role")
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", case):
        raise ValueError("Invalid case name")
    if len(reads) not in (1, 2) or threads < 1 or heap_gb < 1:
        raise ValueError("Expected one or two FASTQ inputs and positive resource limits")
    rna = role == "tumor_RNA"
    return [str(executable), f"-Xmx{heap_gb}g", "analyze", "rna-seq" if rna else "exome-seq",
            "--threads", str(threads), "--species", "hsa", "--rna" if rna else "--dna",
            *(str(Path(p).resolve(strict=True)) for p in reads), f"{case}_{role}_mixcr"]


def license_path() -> Path:
    auth = os.environ.get("MI_LICENSE_FILE")
    if not auth or not Path(auth).is_file() or not os.access(auth, os.R_OK):
        raise RuntimeError("Provide a readable MI_LICENSE_FILE for the reference run")
    return Path(auth).absolute()


def run_reference(executable: Path, role: str, reads: tuple[Path, ...], case: str,
                  output: Path, *, threads: int, heap_gb: int, timeout: float | None, java: Path | None = None):
    """Never echo the environment or capture raw diagnostics in a workflow log."""
    env = {key: os.environ[key] for key in os.environ if key not in ("MI_LICENSE", "MI_LICENSE_FILE")}
    env["MI_LICENSE_FILE"] = str(license_path())
    if java is not None:
        if java.name != "java" or not java.is_file() or not os.access(java, os.X_OK):
            raise ValueError("Invalid MiXCR java executable")
        env["PATH"] = os.pathsep.join((str(java.absolute().parent), env.get("PATH", os.defpath)))
    args = reference_command(executable.absolute(), role, reads, case, threads, heap_gb)
    output.mkdir(parents=True, exist_ok=False)
    start = monotonic()
    try:
        status = subprocess.run(args, cwd=output, env=env, stdin=subprocess.DEVNULL,
                                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise RuntimeError("MiXCR reference timed out") from None
    if status.returncode:
        raise RuntimeError(f"MiXCR reference failed with exit code {status.returncode}")
    stem = args[-1]
    if not (output / f"{stem}.align.report.json").is_file():
        raise RuntimeError("MiXCR returned without an alignment report")
    return dict(engine="licensed_reference", role=role, preset=args[3], threads=threads,
                seconds=round(monotonic()-start, 3),
                tables=sorted(p.name for p in output.glob(f"{stem}.clones*.tsv")))


REPORT_STAGES = ("align", "assemble", "assembleContigs")
CHAINS = frozenset(("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"))
CLONE_HEADER = (
    "cloneId readCount readFraction targetSequences targetQualities "
    "allVHitsWithScore allDHitsWithScore allJHitsWithScore allCHitsWithScore "
    "allVAlignments allDAlignments allJAlignments allCAlignments "
    "nSeqFR1 minQualFR1 nSeqCDR1 minQualCDR1 nSeqFR2 minQualFR2 nSeqCDR2 minQualCDR2 "
    "nSeqFR3 minQualFR3 nSeqCDR3 minQualCDR3 nSeqFR4 minQualFR4 "
    "aaSeqFR1 aaSeqCDR1 aaSeqFR2 aaSeqCDR2 aaSeqFR3 aaSeqCDR3 aaSeqFR4 refPoints"
).split()


def _check(ok, reason):
    if not ok:
        raise RuntimeError(f"Invalid MiXCR reference output: {reason}")


def _check_table(path, expected_rows, ids):
    counts = []
    with path.open(encoding="utf-8", newline="") as stream:
        records = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        _check(next(records, None) == CLONE_HEADER, f"{path.name} header")
        for line, row in enumerate(records, 2):
            reason = f"{path.name} row {line}"
            _check(len(row) == len(CLONE_HEADER) and row[CLONE_HEADER.index("nSeqCDR3")], reason)
            _check(re.fullmatch(r"[0-9]+", row[0]) and re.fullmatch(r"[0-9]+(?:\.0+)?", row[1]), reason)
            clone_id, reads = int(row[0]), int(row[1].partition(".")[0])
            fraction = float(row[2])
            _check(clone_id not in ids and reads > 0 and 0 < fraction <= 1, reason)
            ids.add(clone_id)
            counts.append((reads, fraction))
    _check(len(counts) == expected_rows, f"{path.name} clone count")
    total = sum(n for n, _ in counts)
    _check(all(math.isclose(n / total, f, rel_tol=1e-12) for n, f in counts), f"{path.name} read fractions")
    return total


def validate_export(output: Path, stem: str, reads: tuple[Path, ...], run: dict) -> dict:
    """Require the standard 4.7.0 per-chain export, including the empty-set convention."""
    try:
        reports = []
        for stage in REPORT_STAGES:
            path = output / f"{stem}.{stage}.report.json"
            _check(path.is_file() and not path.is_symlink(), f"missing or linked {stage} report")
            reports.append(json.loads(path.read_bytes()))
        align, assembly, contigs = reports
        version = align["version"]
        _check(version.split(";")[0] == "4.7.0" and all(r["version"] == version for r in reports), "version")
        args = shlex.split(align["commandLine"])
        material = "--rna" if run["role"] == "tumor_RNA" else "--dna"
        _check(args[0] == "align" and material in args and
               args[args.index("--species") + 1] == "hsa" and
               args[args.index("--preset") + 1] == run["preset"] and
               args[args.index("--threads") + 1] == str(run["threads"]), "alignment parameters")
        _check(align["inputFiles"] == [str(p.resolve(strict=True)) for p in reads], "alignment inputs")
        bundles = align["totalReadsProcessed"]
        _check(type(bundles) is int and bundles >= 0, "input count")
        usage = assembly["clonalChainUsage"]
        chains = {k: value["total"] for k, value in usage["chains"].items() if value["total"]}
        _check(chains.keys() <= CHAINS and all(type(n) is int and n > 0 for n in chains.values()), "chain usage")
        total = sum(chains.values())
        _check(total == assembly["clones"] == usage["total"] == contigs["finalCloneCount"], "clone totals")
        expected = {f"{stem}.clones_{chain}.tsv": n for chain, n in chains.items()} or {f"{stem}.clones.tsv": 0}
        tables = sorted(output.glob(f"{stem}.clones*.tsv"))
        _check([p.name for p in tables] == sorted(expected) == run["tables"], "missing or extra clone tables")
        ids = set()
        reads_in_clones = 0
        hashes = {}
        for table in tables:
            _check(table.is_file() and not table.is_symlink(), "missing or linked clone table")
            reads_in_clones += _check_table(table, expected[table.name], ids)
            hashes[table.name] = sha256(table.read_bytes()).hexdigest()
        _check(reads_in_clones == assembly["readsInClones"] == contigs["totalReadsProcessed"], "read totals")
        return dict(version=version, totalReadsProcessed=bundles, clones=total, chains=chains,
                    readsInClones=reads_in_clones, table_sha256=hashes)
    except (ValueError, IndexError, KeyError, TypeError, AttributeError, csv.Error, OverflowError):
        # Avoid leaking raw FASTQ, TSV or report fields through parser exception messages.
        raise RuntimeError("Invalid MiXCR reference report or clone table") from None
