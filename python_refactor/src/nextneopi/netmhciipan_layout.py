"""Audit NetMHCIIpan 4.1 size hypotheses and read an independent toy fixture."""

from collections import Counter
from dataclasses import dataclass
from struct import Struct
from typing import Sequence


MemberKey = tuple[int, int, int]


def paired_width_counts(
    without_context: Sequence[MemberKey], with_context: Sequence[MemberKey]
) -> dict[int, int]:
    """Compare already normalized (fold, width, seed) manifest keys in order."""
    if tuple(without_context) != tuple(with_context):
        raise ValueError("context and no-context member keys differ in order or content")
    if not without_context or len(set(without_context)) != len(without_context):
        raise ValueError("member keys must be nonempty and unique")
    widths = [width for _, width, _ in without_context]
    if min(widths) < 1:
        raise ValueError("hidden widths must be positive")
    return dict(sorted(Counter(widths).items()))


@dataclass(frozen=True)
class SizeComparison:
    observed_bytes: int
    candidate_bytes: int

    @property
    def unexplained_bytes(self) -> int:
        return self.observed_bytes - self.candidate_bytes


def compare_dense_size(
    observed_bytes: int, width_counts: dict[int, int], input_width: int
) -> SizeComparison:
    """Compare with a hypothetical float32 dense network and two outputs.

    The arithmetic includes one bias per hidden and output neuron. It assumes
    no file headers and provides no layout, member offsets, or release decoder.
    """
    if observed_bytes < 0 or input_width < 1 or not width_counts:
        raise ValueError("expected a valid observed size, input width, and ensemble")
    if any(width < 1 or count < 1 for width, count in width_counts.items()):
        raise ValueError("hidden widths and multiplicities must be positive")
    scalars = sum(
        count * ((input_width + 1) * width + 2 * (width + 1))
        for width, count in width_counts.items()
    )
    return SizeComparison(observed_bytes=observed_bytes, candidate_bytes=4 * scalars)


@dataclass(frozen=True)
class SyntheticNetwork:
    hidden_rows: tuple[tuple[float, ...], ...]
    output_rows: tuple[tuple[float, ...], ...]


_SYNTHETIC_HEADER = Struct("<8sHH")
_SYNTHETIC_MAGIC = b"II_SYN01"


def decode_synthetic_network(data: bytes) -> SyntheticNetwork:
    """Read the toy fixture, with little-endian float32 rows and last-column biases.

    A magic value and explicit dimensions identify this project fixture. Each
    row holds a neuron's incoming coefficients followed by its bias.
    """
    if len(data) < _SYNTHETIC_HEADER.size:
        raise ValueError("incomplete synthetic fixture header")
    magic, input_width, hidden_width = _SYNTHETIC_HEADER.unpack_from(data)
    if magic != _SYNTHETIC_MAGIC or not input_width or not hidden_width:
        raise ValueError("invalid synthetic fixture header")
    hidden_row = Struct(f"<{input_width + 1}f")
    output_row = Struct(f"<{hidden_width + 1}f")
    hidden_start = _SYNTHETIC_HEADER.size
    output_start = hidden_start + hidden_width * hidden_row.size
    if len(data) != output_start + 2 * output_row.size:
        raise ValueError("incorrect synthetic fixture payload length")
    return SyntheticNetwork(
        hidden_rows=tuple(hidden_row.iter_unpack(data[hidden_start:output_start])),
        output_rows=tuple(output_row.iter_unpack(data[output_start:])),
    )
