"""Bounded in-memory DNA sort buckets with lossless overflow to local scratch."""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import ctypes as ct
import os
from tempfile import TemporaryFile
import zlib


_CHUNK = 1 << 19


def codec():
    """No new dependency for builds where the shared zstd library is absent."""
    if not hasattr(os, "pread"):
        return None
    try:
        lib = ct.CDLL("libzstd.so.1")
        size = ct.c_size_t
        params = (ct.c_void_p, size, ct.c_void_p, size)
        for fn, args in (("ZSTD_compressBound", (size,)), ("ZSTD_compress", (*params, ct.c_int)),
                         ("ZSTD_decompress", params), ("ZSTD_isError", (size,))):
            op = getattr(lib, fn)
            op.argtypes = args
            op.restype = ct.c_uint if fn == "ZSTD_isError" else size
        return lib
    except (OSError, AttributeError):
        return None


class _Bucket:
    def __init__(self, owner):
        self.owner = owner
        self.data = bytearray()
        self.chunks = []

    def write(self, data):
        self.data.extend(data)
        if len(self.data) >= _CHUNK:
            self.flush()

    def flush(self):
        if self.data:
            self.owner.queue(self, bytes(self.data))
            self.data.clear()


class PackedSpill:
    """Keep source order across concurrent compression and parallel sorting."""

    def __init__(self, stack: ExitStack, scratch, lib, n, workers, memory):
        self.lib = lib
        self.capacity = memory
        self.file = stack.enter_context(TemporaryFile(dir=scratch))
        self.buckets = [_Bucket(self) for _ in range(n)]
        self.pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        self.depth = 2 * workers
        self.queueing = deque()

    def _compress(self, data):
        capacity = self.lib.ZSTD_compressBound(len(data))
        dest = ct.create_string_buffer(capacity)
        n = self.lib.ZSTD_compress(dest, capacity, data, len(data), 1)
        if self.lib.ZSTD_isError(n):
            raise OSError("Failed to compress DNA sort partition")
        return dest[:n]

    def _commit(self):
        bucket, size, future = self.queueing.popleft()
        data = future.result()
        if len(data) <= self.capacity:
            self.capacity -= len(data)
            bucket.chunks.append((size, data))
        else:
            offset = self.file.tell()
            self.file.write(data)
            bucket.chunks.append((size, (offset, len(data), zlib.crc32(data))))

    def queue(self, bucket, data):
        self.queueing.append((bucket, len(data), self.pool.submit(self._compress, data)))
        if len(self.queueing) >= self.depth:
            self._commit()

    def finish(self):
        for bucket in self.buckets:
            bucket.flush()
        while self.queueing:
            self._commit()
        self.file.flush()
        self.pool.shutdown()

    def unpack(self, i):
        # One sort worker owns each bucket. pread never changes a shared offset.
        chunks = self.buckets[i].chunks
        for size, payload in chunks:
            if isinstance(payload, tuple):
                offset, length, crc = payload
                payload = os.pread(self.file.fileno(), length, offset)
                if len(payload) != length or zlib.crc32(payload) != crc:
                    raise OSError("Damaged DNA sort partition in scratch")
            dest = ct.create_string_buffer(size)
            if self.lib.ZSTD_decompress(dest, size, payload, len(payload)) != size:
                raise OSError("Failed to decompress DNA sort partition")
            yield dest.raw
        chunks.clear()
