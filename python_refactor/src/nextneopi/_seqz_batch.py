"""Optional eight-lane evaluation of interior BAQ blocks, in read order."""
import ctypes as ct
from collections import defaultdict
from functools import lru_cache
from itertools import islice
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from .base_alignment_quality import ERROR_PROBABILITY, GAP_OPEN, GAP_EXTEND, MATCH_OPS


@lru_cache(maxsize=1)
def kernel():
    compiler = shutil.which("g++")
    source = Path(__file__).with_suffix(".cpp")
    if not compiler or not source.is_file():
        return None
    try:
        with Path("/proc/cpuinfo").open() as cpu:
            flags = [s.split() for s in cpu if s.startswith("flags")]
        if not flags or not all("avx512f" in s for s in flags):
            return None
        with TemporaryDirectory(prefix="seqz-baq-", ignore_cleanup_errors=True) as directory:
            output = Path(directory) / "batch.so"
            subprocess.run([compiler, "-O3", "-mavx512f", "-std=c++17", "-fPIC", "-shared",
                            "-ffp-contract=off", "-fno-fast-math", str(source), "-o", str(output)],
                           check=True, capture_output=True, timeout=60)
            fn = ct.CDLL(str(output)).seqz_batch
        fn.argtypes = [ct.c_int, ct.c_int, ct.c_char_p, ct.c_void_p, ct.c_void_p, ct.c_double, ct.c_double]
        fn.restype = ct.c_int
        return fn
    except (OSError, AttributeError, subprocess.SubprocessError):
        return None


def evaluate(fn, n, packed):
    count = len(packed)
    if count < 8 or count % 8 or count > 8192 or not 8 <= n <= 1000:
        return None
    data = b"".join(packed)
    if len(data) != count * (3 * n + 6):
        return None
    result = bytearray(n * count)
    buffer = (ct.c_ubyte * len(result)).from_buffer(result)
    if fn(n, count, data, buffer, ERROR_PROBABILITY.buffer_info()[0], GAP_OPEN, GAP_EXTEND):
        return result
    return None


def prepare(reads, upper, fn):
    """Group by read length only for BAQ. Return every record in its original order."""
    while block := list(islice(reads, 1024)):
        groups = defaultdict(list)
        for i, (read, start, end) in enumerate(block):
            n = end - start
            if (start < 3 or end+3 > len(upper) or n < 8 or n > 1000
                    or read.query_length != n or read.has_tag("BQ") or read.has_tag("ZQ")):
                continue
            cigar = read.cigartuples
            if not cigar or len(cigar) != 1 or cigar[0][0] not in MATCH_OPS or cigar[0][1] != n:
                continue
            q = read.query_qualities
            if q is None or len(q) != n or q[0] == 255:
                continue
            data = (upper[start-3:end+3] + read.query_sequence.upper()).encode("ascii") + bytes(q)
            groups[n].append((i, data))
        qualities = [None] * len(block)
        for n, group in groups.items():
            count = len(group) // 8 * 8
            if count:
                result = evaluate(fn, n, [x[1] for x in group[:count]])
                if result is not None:
                    for j in range(count):
                        qualities[group[j][0]] = result[n*j:n*(j+1)]
        yield from zip(block, qualities, strict=True)
