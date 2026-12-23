"""Conservative, bounded-memory prefilter for large coordinate blacklists."""
import numpy as np
from numba import njit


@njit(cache=True, nogil=True)
def _filter(data, table, bins, width):
    """Copy unrecognized lines and all point pairs within indexed bins."""
    output = np.empty_like(data)
    size = i = 0
    while i < len(data):
        start = i
        outside = False
        plain = True
        for arm in range(2):
            code = 0
            digits = 0
            while i < len(data) and data[i] != 58:  # colon
                ch = data[i]
                if digits == 2 or not (48 <= ch <= 57 or 65 <= ch <= 90 or 97 <= ch <= 122):
                    break
                code = code * 256 + ch
                i += 1
                digits += 1
            if digits == 0 or i >= len(data) or data[i] != 58:
                plain = False
                break
            i += 1
            number = 0
            first = i
            while i < len(data) and 48 <= data[i] <= 57 and i - first < 10:
                number = number * 10 + data[i] - 48
                i += 1
            separator = 9 if arm == 0 else 10
            if i == first or i >= len(data) or data[i] != separator:
                plain = False
                break
            row = table[code]
            tile = (number - 1) // width
            if row < 0 or tile < 0 or tile >= bins.shape[1] or not bins[row, tile]:
                outside = True
            if not arm:
                i += 1
        while i < len(data) and data[i] != 10:
            i += 1
        i += i < len(data)
        if not plain or not outside:
            for j in range(start, i):
                output[size] = data[j]
                size += 1
    return output[:size]


def point_filter(point_bins, width):
    """Only short ASCII reference names take the fast path. Keep all other syntax."""
    references = {chrom: tiles for chrom, tiles in point_bins.items()
                  if 1 <= len(chrom) <= 2 and chrom.isascii() and chrom.isalnum()}
    if not references or any(min(tiles) < 0 for tiles in references.values()):
        return None
    size = 1 + max(max(tiles) for tiles in references.values())
    if size * len(references) > 16 * 1024 * 1024:
        return None
    table = np.full(65536, -1, dtype=np.int32)
    bins = np.zeros((len(references), size), dtype=np.uint8)
    for index, (chrom, tiles) in enumerate(references.items()):
        table[int.from_bytes(chrom.encode("ascii"), "big")] = index
        if chrom == "MT":
            table[ord("M")] = index
        bins[index, list(tiles)] = 1

    def selected(chunk):
        data = np.frombuffer(chunk.encode("utf-8"), dtype=np.uint8)
        return _filter(data, table, bins, width).tobytes().decode("utf-8")

    return selected
