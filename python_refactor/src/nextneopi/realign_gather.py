"""Stable native merge and indexing for coordinate-sorted realignment shards."""
import ctypes as c
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from .dna_native import library
from .dna_steps import gather_recalibrated_bams


def gather_realigned(args):
    def baseline():
        gather_recalibrated_bams(args)
        return "base"

    if (os.environ.get("NEXTNEOPI_REALIGN_MERGE", "native") != "native"
            or args.coordinate_order_engine != "python" or args.threads < 4 or not args.inputs):
        return baseline()
    lib = library("realign_gather")
    if lib is None:
        return baseline()
    fn = lib.gather
    fn.argtypes = [c.POINTER(c.c_char_p), c.c_int, c.c_char_p, c.c_char_p, c.c_char_p, c.c_int]
    fn.restype = c.c_int
    files = tuple(map(os.fsencode, args.inputs))
    for i, path in enumerate(args.inputs):
        with pysam.AlignmentFile(str(path), "rb", check_sq=False) as source:
            if not i:
                dictionary = source.references, source.lengths
                header = source.header.to_dict()
            elif (source.references, source.lengths) != dictionary:
                raise ValueError("Coordinate-sorted BAM inputs must share the same reference dictionary")
    header.setdefault("HD", {})["SO"] = "coordinate"
    header["HD"].pop("SS", None)
    output = Path(args.output)
    Path(args.tmp).mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".gather-", dir=output.parent) as tmp:
        staged = Path(tmp) / "result.bam"
        index = Path(tmp) / "result.bam.bai"
        canonical = Path(tmp) / "template.bam"
        with pysam.AlignmentFile(str(canonical), "wb", header=header):
            pass
        status = fn((c.c_char_p * len(files))(*files), len(files), os.fsencode(canonical),
                    os.fsencode(staged), os.fsencode(index), args.threads)
        if status == 0:
            staged.replace(output)
            index.replace(Path(str(output) + ".bai"))
            print(f"native-realign-gather shards={len(files)}", flush=True)
            return "native"
        if status != 1:
            raise OSError("HTSlib realignment merge or index failed")
    return baseline()
