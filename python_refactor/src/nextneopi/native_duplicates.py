"""Compact duplicate candidates for query-name BAMs with one read group."""

import ctypes as ct
import os

import numpy as np

from .dna_native import library
from .sambamba_order import _compiled_block_permutation


_u64 = ct.POINTER(ct.c_uint64)
_i64 = ct.POINTER(ct.c_int64)
_order = ct.CFUNCTYPE(ct.c_int, _u64, _u64, _i64, ct.c_size_t)
_deliver = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.c_size_t)


def packed_mask(source, threads, block_bytes):
    """Leave the original input stream untouched when the fast path declines."""
    groups = source.header.to_dict().get("RG", ())
    if len(groups) > 1 or _compiled_block_permutation is None or not source.is_bam:
        return None
    if groups and not groups[0].get("ID"):
        return None
    group = groups[0]["ID"] if groups else ""
    bits = max(1, (source.nreferences - 1).bit_length())
    if bits > 29 or block_bytes < 40 or not source.filename:
        return None
    kernel = library("markdup")
    if kernel is None:
        return None
    kernel.queryname_mask.argtypes = [
        ct.c_char_p, ct.c_uint, ct.c_char_p, ct.c_uint, ct.c_size_t, _order, _deliver,
    ]
    kernel.queryname_mask.restype = ct.c_int
    result = bytearray()
    errors = []

    @_order
    def reorder(high, low, target, n):
        try:
            keys = tuple(np.ctypeslib.as_array(ptr, (n,)) for ptr in (high, low))
            # Sambamba's unstable order determines the winner of score ties.
            indices = _compiled_block_permutation(*keys)
            np.ctypeslib.as_array(target, (n,))[:] = indices
            return 0
        except BaseException as exc:
            errors.append(exc)
            return -1

    @_deliver
    def deliver(data, n):
        try:
            if n:
                result.extend(ct.string_at(data, n))
            return 0
        except BaseException as exc:
            errors.append(exc)
            return -1

    status = kernel.queryname_mask(os.fsencode(source.filename), threads, group.encode(),
                                  bits, block_bytes, reorder, deliver)
    if errors:
        raise errors[0]
    if status == 1:
        return None
    if status:
        raise OSError("Packed duplicate scan failed")
    return result
