"""Ordered, transactional paired FASTQ trimming for default DNA runs."""

import gzip
import os
import re
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
from itertools import islice, zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import paired_read_qc as qc
from . import paired_read_trimming as trim

_HEADER_SEPARATOR = re.compile(rb"[ \t\v\f]")
_INVALID_QUALITY = re.compile(rb"[^!-~]")


def _records(handle):
    while True:
        line = handle.readline()
        if not line:
            return
        if line in (b"\n", b"\r\n"):
            continue
        if not line.startswith(b"@"):
            raise ValueError("Expected a FASTQ header")
        name = line[1:].rstrip(b"\r\n")
        delim = _HEADER_SEPARATOR.search(name)
        if delim:
            comment = name[delim.end() :]
            name = name[: delim.start()] + (b" " + comment if comment else b"")
        if not name or b"\0" in name:
            raise ValueError("Invalid FASTQ name")
        name.decode("utf-8")
        seq = handle.readline().rstrip(b"\r\n")
        plus = handle.readline()
        while plus and not plus.startswith(b"+"):
            if plus.startswith((b"@", b">")):
                raise ValueError("Missing FASTQ separator")
            seq += plus.rstrip(b"\r\n")
            plus = handle.readline()
        if not seq or not plus or not seq.isascii() or b"\0" in seq:
            raise ValueError("Invalid FASTQ sequence or separator")
        quality = handle.readline().rstrip(b"\r\n")
        while len(quality) < len(seq):
            line = handle.readline()
            if not line:
                raise ValueError("Truncated FASTQ quality")
            quality += line.rstrip(b"\r\n")
        if len(quality) != len(seq) or _INVALID_QUALITY.search(quality):
            raise ValueError("Invalid FASTQ quality")
        yield name, seq, quality


def _pairs(first, second):
    with ExitStack() as stack:
        streams = []
        for path in (first, second):
            plain = stack.enter_context(path.open("rb"))
            magic = plain.peek(2)[:2]
            if magic == b"\x1f\x8b":
                plain = stack.enter_context(gzip.GzipFile(fileobj=plain, mode="rb"))
            streams.append(_records(plain))
        for a, b in zip_longest(*streams):
            if a is None or b is None:
                raise ValueError("Paired FASTQ streams ended at different records")
            yield a, b


def _publish(entries):
    # Keep old results available for rollback. Hide the old receipt before moving
    # either FASTQ and publish the new receipt only after both files are closed.
    moved = []
    installed = []
    try:
        for staged, dest in reversed(entries):
            if os.path.lexists(dest):
                if not dest.is_file() or dest.is_symlink():
                    raise FileExistsError(dest)
                backup = staged.parent / "prior" if staged.name != "prior" else staged.parent / "previous"
                moved.append((backup, dest))
                os.replace(dest, backup)
        for staged, dest in entries:
            installed.append(dest)
            os.replace(staged, dest)
    except BaseException:
        for dest in reversed(installed):
            dest.unlink(missing_ok=True)
        for backup, dest in reversed(moved):
            if backup.exists():
                os.replace(backup, dest)
        raise


@contextmanager
def _transaction(outputs, report):
    with ExitStack() as stack:
        entries = []
        for dest in (*outputs, report):
            dest.parent.mkdir(parents=True, exist_ok=True)
            folder = Path(stack.enter_context(TemporaryDirectory(dir=dest.parent, prefix=".trim-")))
            entries.append((folder / dest.name, dest))
        yield [s for s, _ in entries]
        for staged, _ in entries:
            with staged.open("rb") as stream:
                os.fsync(stream.fileno())
        _publish(entries)


def _native(rows, start, threads, raw):
    hits, widths, stats, kept, reasons, hashes, sizes = raw
    part = qc.PairedReadQC(threads, track_duplicates=False)
    counts = Counter()
    valid = np.flatnonzero(reasons == 0)
    for code, count in zip(*np.unique(reasons, return_counts=True), strict=True):
        counts[trim.FILTER_LABELS[int(code)]] = int(count) * 2
    for i in np.flatnonzero(hits[:, 0] < 0):
        counts["adapter_trimmed_reads"] += 2
        for m in (0, 1):
            adapter = rows[i][m][1][int(kept[i, m]) :]
            counts["adapter_trimmed_bases"] += len(adapter)
            if adapter:
                part.adapters[m][adapter] += 1
    use = ((np.arange(len(rows)) + start) // qc.PACK_SIZE) % part.threads == 0
    length = np.where(hits[:, 0] > 0, sizes.sum(axis=1) - hits[:, 1], hits[:, 1])
    inserts = np.where(hits[:, 1] == 0, qc.MAX_INSERT, np.minimum(length, qc.MAX_INSERT))
    part.inserts = np.bincount(inserts[use], minlength=qc.MAX_INSERT + 1).tolist()
    n = int(widths[4])
    for i, c in enumerate((*part.before, *part.after)):
        m = int(widths[i])
        c.reads = len(rows) if i < 2 else len(valid)
        c.counts = stats[i, : 8 * n].reshape(8, n)[:, :m]
        c.quality = stats[i, 8 * n : 16 * n].reshape(8, n)[:, :m]
        c.kmers = stats[i, 16 * n : -2]
        c.q20, c.q30 = map(int, stats[i, -2:])
    result = []
    for m in (0, 1):
        buf = bytearray()
        for i in valid:
            name, seq, quality = rows[i][m]
            length = int(kept[i, m])
            buf.extend(trim._record(name, seq[:length], quality[:length]))
        result.append(gzip.compress(buf, compresslevel=trim.DEFAULT_TRIM.compression, mtime=0))
    return counts, part, hashes, result


def _evaluate(rows, engine):
    from .trim_stream_kernel import evaluate

    return evaluate(rows, engine)


class _Engine:
    def __init__(self, mode):
        self.mode = mode
        self.fallback = []
        self.batches = Counter()

    def process(self, rows, start, poly_g, threads):
        if poly_g:
            self.mode = "baseline"
        elif self.mode == "auto":
            try:
                from .trim_stream_cuda import available

                self.mode = "gpu" if available() else "cpu"
            except (ImportError, OSError, RuntimeError):
                self.mode = "cpu"
        while self.mode != "baseline":
            try:
                values = _evaluate(rows, self.mode)
            except Exception as exc:
                # Only the optional, side-effect-free kernel is retried.
                # FASTQ parsing, merging, and publication failures propagate.
                self.fallback.append((start, self.mode, type(exc).__name__))
                self.mode = "cpu" if self.mode == "gpu" else "baseline"
                continue
            self.batches[self.mode] += 1
            return _native(rows, start, threads, values)
        self.batches["baseline"] += 1
        return trim._trim_batch(rows, start, poly_g, threads, (True, True), trim.DEFAULT_TRIM)


def write_stream(first, second, outputs, *, report, threads, mode="cpu"):
    if (
        mode not in ("auto", "cpu", "gpu")
        or threads < 2
        or len(outputs) != 2
        or not all(p.suffix == ".gz" for p in outputs)
    ):
        raise ValueError("Expected native mode, parallel threads and two gzip outputs")
    destinations = {p.resolve() for p in (*outputs, report)}
    if len(destinations) != 3 or destinations.intersection(p.resolve() for p in (first, second)):
        raise ValueError("Inputs and outputs must be distinct")
    state = qc.PairedReadQC(threads)
    engine = _Engine(mode)
    decisions = Counter()
    pairs = 0
    with _transaction(outputs, report) as staged:
        with ExitStack() as stack:
            writers = [stack.enter_context(p.open("xb")) for p in staged[:2]]
            source = _pairs(first, second)
            stack.callback(source.close)
            # A single ordered worker owns the device and fallback state. Input
            # parsing, scoring and compression can overlap across adjacent batches.
            worker = stack.enter_context(ThreadPoolExecutor(max_workers=1))
            pending = deque()

            def drain():
                counts, partial, hashes, data = pending.popleft().result()
                decisions.update(counts)
                state.merge_batch(partial, hashes)
                for handle, block in zip(writers, data, strict=True):
                    handle.write(block)

            while rows := list(islice(source, qc.BATCH_SIZE)):
                if pairs == 0:
                    poly_g = rows[0][0][0].startswith(tuple(x.encode() for x in trim.TWO_COLOR_READS))
                pending.append(worker.submit(engine.process, rows, pairs, poly_g, threads))
                pairs += len(rows)
                if len(pending) >= 2:
                    drain()
            while pending:
                drain()
            if not pairs:
                for handle in writers:
                    handle.write(gzip.compress(b"", compresslevel=trim.DEFAULT_TRIM.compression, mtime=0))
        if any(s.reads != pairs for s in state.before):
            raise RuntimeError("Incomplete QC merge")
        cmd = trim.join(
            ["nextneopi", "native-run", "read-trimming", str(first), str(second), *map(str, outputs)]
        )
        trim.write_status(staged[2], state.report(decisions, cmd))
    return decisions, {"pairs": pairs, "batches": dict(engine.batches), "fallback": engine.fallback}
