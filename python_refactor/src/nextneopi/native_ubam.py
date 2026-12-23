"""Native implementation for paired reads. Return False for unsupported inputs."""
import ctypes as c
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import pysam

from .alignment_order import _publish_sort, _records_per_run
from .dna_native import library


def try_paired_ubam(inputs, output, temporary, group, threads, sort_memory, quality_table):
    if len(inputs) != 2 or sys.byteorder != "little" or not group.isascii():
        return False
    if not group or any(ord(ch) < 32 or ord(ch) > 126 for ch in group):
        return False
    cap = _records_per_run(sort_memory)
    if cap < 2 or cap > sys.maxsize or threads < 1:
        return False
    lib = library("ubam")
    if lib is None:
        return False
    fn = lib.paired_ubam
    fn.argtypes = [c.c_char_p] * 7 + [c.c_size_t, c.c_int, c.c_char_p, c.c_size_t]
    fn.restype = c.c_int
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "queryname"},
        "RG": [{"ID": group, "SM": group, "LB": group, "PL": "ILLUMINA"}],
    })
    message = c.create_string_buffer(256)
    with TemporaryDirectory(prefix="native-ubam-", dir=temporary) as folder:
        staged = Path(folder) / "sorted.bam"
        rc = fn(*(os.fsencode(path) for path in (*inputs, staged, folder)),
                group.encode(), (str(header).rstrip("\n") + "\n").encode(), quality_table, cap & ~1, threads, message, len(message))
        if rc == -2:
            return False
        if rc < 0:
            raise ValueError(message.value.decode(errors="replace"))
        _publish_sort(staged, output)
        if os.environ.get("NEXTNEOPI_UBAM_TRACE", "1") == "1":
            print(f"native-ubam runs={rc}", file=sys.stderr)
        return True
