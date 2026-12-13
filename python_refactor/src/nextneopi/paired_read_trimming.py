"""Default fastp-style paired-end overlap trimming and read-quality filtering."""

from argparse import ArgumentParser
from collections import Counter, deque
from collections.abc import Iterable
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass, replace
from gzip import compress
from gzip import open as gzip_open
from itertools import chain, islice
from multiprocessing import get_context
from pathlib import Path
from shlex import join

from pysam import FastxFile

from .fastp_outputs import FastpOutputs, FastqRoute, route_fastq_outputs
from .task_graph import write_status


COMPLEMENT_LETTERS = dict(zip(b"ATCGatcg", b"TAGCTAGC", strict=True))
BASE_COMPLEMENT = bytes(COMPLEMENT_LETTERS.get(value, ord("N")) for value in range(256))
LOW_QUALITY = bytes(int(value < 48) for value in range(256))
PREFIX_MASKS = tuple((1 << (8 * n)) - 1 for n in range(51))
BYTE_LOW_BIT = int.from_bytes(bytes([1]) * 50, "little")
TWO_COLOR_READS = ("NS", "NB", "NDX", "A0")
FILTER_LABELS = {0: "passed_filter_reads", 12: "too_many_N_reads", 16: "too_short_reads", 17: "too_long_reads",
                 20: "low_quality_reads", 24: "low_complexity_reads"}
FAILED_LABELS = {0: b"failed_partner", 12: b"failed_too_many_N_bases", 16: b"failed_too_short",
                 17: b"failed_too_long", 20: b"failed_quality_filter", 24: b"failed_low_complexity"}


@dataclass(frozen=True, slots=True)
class TrimSettings:
    qualified: int = 15
    unqualified: int = 40
    max_n: int = 5
    min_length: int = 15
    max_length: int = 0
    quality_filter: bool = True
    length_filter: bool = True
    adapter_filter: bool = True
    adapter1: bytes = b""
    adapter2: bytes = b""
    front1: int = 0
    front2: int = 0
    tail1: int = 0
    tail2: int = 0
    poly_g: bool | None = None
    poly_g_minimum: int = 10
    poly_x_minimum: int = 0
    maximum1: int = 0
    maximum2: int = 0
    average_quality: int = 0
    complexity: int = 0
    cuts: tuple[tuple[str, int, int], ...] = ()
    overlap_min: int = 30
    overlap_differences: int = 5
    overlap_percent: int = 20
    correct_overlap: bool = False
    detect_paired_adapters: bool = False
    adapters: tuple[bytes, ...] = ()
    evaluate_duplicates: bool = True
    deduplicate: bool = False
    read_limit: int = 0
    compression: int = 4
    umi_loc: str = ""
    umi_len: int = 0
    umi_skip: int = 0
    umi_prefix: bytes = b""
    umi_delim: bytes = b":"


DEFAULT_TRIM = TrimSettings()


def fastp_trim_settings(flags, *, paired):
    """Translate supported fastp arguments for either input layout."""
    if not flags:
        return DEFAULT_TRIM
    parser = ArgumentParser(add_help=False, allow_abbrev=False, exit_on_error=False)
    for short, long, dest, default in (
        ("-q", "--qualified_quality_phred", "qualified", 15), ("-u", "--unqualified_percent_limit", "unqualified", 40),
        ("-n", "--n_base_limit", "max_n", 5), ("-l", "--length_required", "min_length", 15),
        ("-f", "--trim_front1", "front1", 0), ("-t", "--trim_tail1", "tail1", 0),
        ("-F", "--trim_front2", "front2", None), ("-T", "--trim_tail2", "tail2", None),
    ):
        parser.add_argument(short, long, type=int, dest=dest, default=default)
    parser.add_argument("--length_limit", dest="max_length", type=int, default=0)
    parser.add_argument("--poly_g_min_len", dest="poly_g_minimum", type=int, default=10)
    parser.add_argument("-Q", "--disable_quality_filtering", dest="quality_filter", action="store_false")
    parser.add_argument("-L", "--disable_length_filtering", dest="length_filter", action="store_false")
    parser.add_argument("-A", "--disable_adapter_trimming", dest="adapter_filter", action="store_false")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("-g", "--trim_poly_g", dest="poly_g", action="store_true", default=None)
    group.add_argument("-G", "--disable_trim_poly_g", dest="poly_g", action="store_false")
    parser.add_argument("-a", "--adapter_sequence", dest="adapter1", default="")
    parser.add_argument("--adapter_sequence_r2", dest="adapter2", default="")
    parser.add_argument("--adapter_fasta", type=Path)
    parser.add_argument("-x", "--trim_poly_x", action="store_true")
    parser.add_argument("--poly_x_min_len", type=int, default=10)
    parser.add_argument("-e", "--average_qual", dest="average_quality", type=int, default=0)
    parser.add_argument("-y", "--low_complexity_filter", action="store_true")
    parser.add_argument("-Y", "--complexity_threshold", type=int, default=30)
    parser.add_argument("--max_len1", dest="maximum1", type=int, default=0)
    parser.add_argument("--max_len2", dest="maximum2", type=int)
    parser.add_argument("-W", "--cut_window_size", type=int, default=4)
    parser.add_argument("-M", "--cut_mean_quality", type=int, default=20)
    parser.add_argument("-5", "--cut_by_quality5", "--cut_front", dest="cut_front", action="store_true")
    parser.add_argument("-3", "--cut_by_quality3", "--cut_tail", dest="cut_tail", action="store_true")
    parser.add_argument("-r", "--cut_right", action="store_true")
    for direction in ("front", "tail", "right"):
        parser.add_argument(f"--cut_{direction}_window_size", type=int)
        parser.add_argument(f"--cut_{direction}_mean_quality", type=int)
    parser.add_argument("--overlap_len_require", dest="overlap_min", type=int, default=30)
    parser.add_argument("--overlap_diff_limit", dest="overlap_differences", type=int, default=5)
    parser.add_argument("--overlap_diff_percent_limit", dest="overlap_percent", type=int, default=20)
    parser.add_argument("-c", "--correction", dest="correct_overlap", action="store_true")
    parser.add_argument("-2", "--detect_adapter_for_pe", dest="detect_paired_adapters", action="store_true")
    parser.add_argument("--dont_eval_duplication", dest="evaluate_duplicates", action="store_false")
    parser.add_argument("-D", "--dedup", dest="deduplicate", action="store_true")
    parser.add_argument("-P", "--reads_to_process", dest="read_limit", type=int, default=0)
    parser.add_argument("-z", "--compression", type=int, default=4)
    parser.add_argument("-U", "--umi", action="store_true")
    parser.add_argument("--umi_loc", choices=("index1", "index2", "read1", "read2", "per_index", "per_read"),
                        default="")
    parser.add_argument("--umi_len", type=int, default=0)
    parser.add_argument("--umi_skip", type=int, default=0)
    parser.add_argument("--umi_prefix", default="")
    parser.add_argument("--umi_delim", default=":")
    namespace, unsupported = parser.parse_known_args(flags)
    values = vars(namespace)
    if unsupported:
        return None
    if not paired and any(values[name] for name in ("front2", "tail2", "adapter2", "maximum2",
                                                    "correct_overlap", "detect_paired_adapters")):
        raise ValueError("These fastp settings require paired FASTQ input")
    if values.pop("umi"):
        location = values["umi_loc"]
        if (not location or values["umi_skip"] < 0 or values["umi_len"] < 0
                or location in {"read1", "read2", "per_read"} and values["umi_len"] == 0):
            raise ValueError("A fastp UMI needs a location and a positive length for read-based UMIs")
        if not paired and location in {"read2", "per_read"}:
            raise ValueError("The fastp UMI location requires paired FASTQ input")
    else:
        values["umi_loc"] = ""
    for option in ("umi_prefix", "umi_delim"):
        if any(character.isspace() for character in values[option]):
            raise ValueError("Whitespace is invalid in fastp UMI identifiers")
        values[option] = values[option].encode("ascii")
    for name in ("adapter1", "adapter2"):
        sequence = b"" if values[name].lower() == "auto" else values[name].upper().encode("ascii")
        if sequence.translate(None, b"ACGTN"):
            raise ValueError("fastp adapter sequences must use A, C, G, T and N")
        values[name] = sequence
    for end in ("front", "tail"):
        if values[f"{end}2"] is None:
            values[f"{end}2"] = values[f"{end}1"]
    if values["maximum2"] is None:
        values["maximum2"] = values["maximum1"]
    if adapter_file := values.pop("adapter_fasta"):
        with FastxFile(str(adapter_file)) as records:
            values["adapters"] = tuple(record.sequence.upper().encode("ascii") for record in records)
        if any(not adapter or adapter.translate(None, b"ACGTN") for adapter in values["adapters"]):
            raise ValueError("Invalid sequence in fastp adapter FASTA")
    poly_x = values.pop("trim_poly_x")
    poly_x_minimum = values.pop("poly_x_min_len")
    values["poly_x_minimum"] = poly_x_minimum if poly_x else 0
    complexity = values.pop("complexity_threshold")
    values["complexity"] = complexity if values.pop("low_complexity_filter") else 0
    width, quality = values.pop("cut_window_size"), values.pop("cut_mean_quality")
    cuts = []
    for direction in ("front", "tail", "right"):
        enabled = values.pop(f"cut_{direction}")
        specific_width = values.pop(f"cut_{direction}_window_size")
        specific_quality = values.pop(f"cut_{direction}_mean_quality")
        if enabled:
            cuts.append((direction, width if specific_width is None else specific_width,
                         quality if specific_quality is None else specific_quality))
    if any(window < 1 or not 0 <= mean <= 93 for _, window, mean in cuts):
        raise ValueError("Invalid fastp quality cutting window or mean")
    values["cuts"] = tuple(cuts)
    if not (0 <= values["qualified"] <= 93 and 0 <= values["unqualified"] <= 100 and values["poly_g_minimum"] > 0):
        raise ValueError("Invalid fastp base-quality or poly-G thresholds")
    if (not 0 <= values["average_quality"] <= 93 or not 0 <= values["complexity"] <= 100
            or not 0 <= values["overlap_percent"] <= 100 or values["overlap_min"] < 1
            or min(values[name] for name in ("overlap_differences", "poly_x_minimum", "maximum1", "maximum2")) < 0):
        raise ValueError("Invalid fastp overlap, complexity, quality or clipping settings")
    if not 1 <= values["compression"] <= 9 or values["read_limit"] < 0 or (poly_x and poly_x_minimum < 1):
        raise ValueError("Invalid fastp compression, FASTQ read limit, or poly-X length")
    if any(values[name] < 0 for name in ("max_n", "min_length", "max_length", "front1", "front2", "tail1", "tail2")):
        raise ValueError("fastp read lengths, clipping sizes and the N limit must be nonnegative")
    return TrimSettings(**values)


def _overlap_mismatches(left: int, right: int, length: int) -> int:
    differing_bits = (left ^ right) & PREFIX_MASKS[length]
    differing_bits |= differing_bits >> 4
    differing_bits |= differing_bits >> 2
    differing_bits |= differing_bits >> 1
    return (differing_bits & BYTE_LOW_BIT).bit_count()


def _candidate_offsets(anchor: bytes, sequence: bytes, limit: int, pieces: int, width: int) -> Iterable[int]:
    if not width:
        return range(limit)
    # With at most pieces - 1 mismatches in disjoint seeds, at least one of the seeds must match exactly.
    offsets = set()
    for start in range(0, pieces * width, width):
        seed = anchor[start:start + width]
        position = sequence.find(seed, start)
        while start <= position < start + limit:
            offsets.add(position - start)
            position = sequence.find(seed, position + 1)
    return sorted(offsets)


def paired_overlap(first: bytes, second: bytes, *, min_overlap: int = 30, max_differences: int = 5,
                   difference_fraction: float = 0.2, inclusive: bool = False) -> tuple[int, int] | None:
    first_length, second_length = len(first), len(second)
    right_sequence = second.translate(BASE_COMPLEMENT)[::-1]
    left = int.from_bytes(first, "little")
    right = int.from_bytes(right_sequence, "little")
    pieces = max_differences + 1
    width = min(first_length, second_length, min_overlap, 50) // pieces
    if min(first_length, second_length) < min_overlap:
        return None
    for offset in _candidate_offsets(right_sequence, first, first_length - min_overlap + inclusive, pieces, width):
        overlap = min(first_length - offset, second_length)
        allowed = min(max_differences, int(overlap * difference_fraction))
        # The released search rejects a candidate during the first 50 comparisons.
        if _overlap_mismatches(left >> (offset * 8), right, min(overlap, 50)) <= allowed:
            return offset, overlap
    for backwards in _candidate_offsets(first, right_sequence, second_length - min_overlap + inclusive, pieces, width):
        overlap = min(first_length, second_length - backwards)
        allowed = min(max_differences, int(overlap * difference_fraction))
        if _overlap_mismatches(left, right >> (backwards * 8), min(overlap, 50)) <= allowed:
            return -backwards, overlap
    return None


def _poly_g_length(sequence: bytes, minimum: int = 10) -> int:
    leftmost_g = len(sequence) - 1
    mismatches = 0
    accepted = 0
    for index in range(len(sequence) - 1, -1, -1):
        distance = len(sequence) - index
        if sequence[index] == ord("G"):
            leftmost_g = index
        else:
            mismatches += 1
        if mismatches > 5 or (distance >= minimum and mismatches > distance // 8):
            break
        accepted = distance
    return leftmost_g if accepted >= minimum else len(sequence)


def _poly_x_length(sequence, minimum):
    if len(sequence) < minimum:
        return len(sequence)
    counts = Counter()
    best = len(sequence)
    for size, base in enumerate(reversed(sequence), 1):
        counts[base] += 1
        majority, amount = counts.most_common(1)[0]
        if size >= minimum:
            if majority in b"ACGT" and size - amount <= min(5, size // 8):
                best = len(sequence) - size
            elif size >= minimum + 5:
                break
    return best


def _trim_ends(sequence, quality, front, tail, poly_g, settings):
    begin, end = min(front, len(sequence)), max(0, len(sequence) - tail)
    for direction, width, mean in settings.cuts:
        if begin >= end:
            break
        width = min(width, end - begin)
        threshold = (mean + 33) * width
        if direction == "tail":
            while end - begin >= width and sum(quality[end - width:end]) < threshold:
                end -= 1
            if end - begin < width:
                end = begin
        else:
            probe = begin
            while probe + width <= end:
                failing = sum(quality[probe:probe + width]) < threshold
                if failing == (direction == "right"):
                    break
                probe += 1
            if direction == "front":
                begin = probe if probe + width <= end else end
            elif probe + width <= end:
                end = probe
    sequence, quality = sequence[begin:end], quality[begin:end]
    if poly_g:
        sequence = sequence[:_poly_g_length(sequence, settings.poly_g_minimum)]
    return sequence, quality[:len(sequence)]


def _correct_overlap(sequences, qualities, offset, overlap):
    left, right = map(bytearray, sequences)
    q1, q2 = map(bytearray, qualities)
    for column in range(overlap):
        i = max(0, offset) + column
        j = len(right) - 1 - (max(0, -offset) + column)
        rb = BASE_COMPLEMENT[right[j]]
        if left[i] == rb:
            continue
        if q1[i] >= 63 and q2[j] <= 48 and left[i] in b"ACGT":
            right[j], q2[j] = BASE_COMPLEMENT[left[i]], q1[i]
        elif q2[j] >= 63 and q1[i] <= 48 and rb in b"ACGT":
            left[i], q1[i] = rb, q2[j]
    return (bytes(left), bytes(right)), (bytes(q1), bytes(q2))


def _filter_code(sequence: bytes, quality: bytes, settings=DEFAULT_TRIM) -> int:
    if not sequence:
        return 16
    if settings.quality_filter:
        low = (quality.translate(LOW_QUALITY).count(1) if settings.qualified == 15 else
               sum(value < settings.qualified + 33 for value in quality))
        if low * 100 > len(sequence) * settings.unqualified:
            return 20
        if settings.average_quality and sum(quality) < (33 + settings.average_quality) * len(sequence):
            return 20
        if sequence.count(b"N") > settings.max_n:
            return 12
    if settings.length_filter:
        if len(sequence) < settings.min_length:
            return 16
        if settings.max_length and len(sequence) > settings.max_length:
            return 17
    if settings.complexity and sum(a != b for a, b in zip(sequence, sequence[1:])) * 100 < (
            settings.complexity * max(1, len(sequence) - 1)):
        return 24
    return 0


def _fastq_pair(reads):
    return tuple((read.name.encode() + (b" " + read.comment.encode() if read.comment else b""),
                  read.sequence.encode("ascii"), read.quality.encode("ascii")) for read in reads)


def _extract_umi(reads, settings):
    location = settings.umi_loc
    if not location:
        return reads
    components = []
    clipped = list(reads)
    if location in {"index1", "index2", "per_index"}:
        parts = reads[0][0].split(maxsplit=1)
        elements = parts[-1].rsplit(b":", 1)[-1].split(b"+") if len(parts) == 2 else []
        indexes = (1,) if location == "index2" else (0, 1) if location == "per_index" else (0,)
        for index in indexes:
            if index < len(elements) and elements[index] and not elements[index].translate(None, b"ACGTNacgtn"):
                components.append(elements[index].upper())
    else:
        selected = (1,) if location == "read2" else (0, 1) if location == "per_read" else (0,)
        for index in selected:
            name, sequence, quality = reads[index]
            if len(sequence) < settings.umi_len + settings.umi_skip:
                return reads
            components.append(sequence[:settings.umi_len])
            cut = settings.umi_len + settings.umi_skip
            clipped[index] = name, sequence[cut:], quality[cut:]
    if not components:
        return reads
    umi = b"_".join(components)
    if settings.umi_prefix:
        umi = settings.umi_prefix + b"_" + umi
    output = []
    for name, sequence, quality in clipped:
        identifier, space, comment = name.partition(b" ")
        suffix = identifier[-2:] if identifier.endswith((b"/1", b"/2")) else b""
        template = identifier[:-2] if suffix else identifier
        output.append((template + settings.umi_delim + umi + suffix + space + comment, sequence, quality))
    return tuple(output)


def _record(name, sequence, quality):
    return b"@" + name + b"\n" + sequence + b"\n+\n" + quality + b"\n"


def _failed_record(original, name, sequence, quality, code):
    if not sequence:
        _, sequence, quality = original
    return _record(name + b" " + FAILED_LABELS[code], sequence, quality)


def _merge_overlap(first, second, q1, q2, offset):
    """Construct a single forward-oriented consensus over the template's overlap."""
    reverse = second.translate(BASE_COMPLEMENT)[::-1]
    q2 = q2[::-1]
    # For a negative offset, both reads have run past the end of a
    # short template. Do not append these flanking adapter bases.
    stop = offset + len(reverse)
    if stop <= 0:
        return b"", b""
    overlap_end = min(len(first), stop)
    begin = max(0, offset)
    bases, quality = bytearray(first[:begin]), bytearray(q1[:begin])
    for i in range(begin, overlap_end):
        j = i - offset
        left, right = first[i], reverse[j]
        a, b = q1[i], q2[j]
        if (b > a and right != ord("N")) or left == ord("N"):
            bases.append(right)
            quality.append(b)
        else:
            bases.append(left)
            quality.append(a)
    if offset >= 0 and len(first) > stop:
        bases.extend(first[overlap_end:])
        quality.extend(q1[overlap_end:])
    else:
        bases.extend(reverse[max(0, overlap_end - offset):])
        quality.extend(q2[max(0, overlap_end - offset):])
    return bytes(bases), bytes(quality)


def _route_pair(original, names, sequences, qualities, decisions, qc, settings, routing):
    files = tuple(_record(*read) for read in zip(names, sequences, qualities, strict=True))
    codes = tuple(_filter_code(seq, qual, settings) for seq, qual in zip(sequences, qualities, strict=True))
    paired = not any(codes)
    if routing.merged is not None:
        overlap = paired_overlap(*sequences, min_overlap=settings.overlap_min,
                                 max_differences=settings.overlap_differences,
                                 difference_fraction=settings.overlap_percent / 100, inclusive=True)
        if overlap is not None:
            seq, qual = _merge_overlap(*sequences, *qualities, overlap[0])
            if _filter_code(seq, qual, settings) == 0:
                decisions["merged_pairs"] += 1
                decisions["passed_filter_reads"] += 2
                if qc is not None:
                    qc.add_filtered(sequences, qualities)
                name, _, comment = names[0].partition(b" ")
                if name.endswith(b"/1"):
                    name = name[:-2]
                header = name + b" " + (comment + b" " if comment else b"") + b"merged"
                return FastqRoute(files if paired else (), _record(header, seq, qual))
    if paired:
        decisions["passed_filter_reads"] += 2
        if qc is not None:
            qc.add_filtered(sequences, qualities)
        return FastqRoute(files)
    if bool(codes[0]) != bool(codes[1]):
        surviving = 0 if codes[0] == 0 else 1
        failed = 1 - surviving
        destination = (routing.unpaired1, routing.unpaired2)[surviving]
        if destination is not None or routing.include_unmerged:
            decisions["passed_filter_reads"] += 1
            decisions["unpaired_reads"] += 1
            decisions[FILTER_LABELS[codes[failed]]] += 1
            if qc is not None:
                qc.after[surviving].add(sequences[surviving], qualities[surviving])
            rejected = _failed_record(original[failed], names[failed], sequences[failed], qualities[failed], codes[failed])
            return FastqRoute(singleton=(surviving, files[surviving]), failed=(rejected,))
    decisions[FILTER_LABELS[max(codes)]] += 2
    rejected = tuple(_failed_record(raw, name, seq, qual, code) for raw, name, seq, qual, code in
                     zip(original, names, sequences, qualities, codes, strict=True))
    return FastqRoute(failed=rejected)


def _trim_pair(pair, index, poly_g, decisions, qc, settings, routing=None):
    names, sequences, qualities = zip(*pair, strict=True)
    if qc is not None:
        qc.add_raw(sequences, qualities)
    if settings.umi_loc:
        names, sequences, qualities = zip(*_extract_umi(pair, settings), strict=True)
    if poly_g or any((settings.front1, settings.front2, settings.tail1, settings.tail2, settings.cuts)):
        sequences, qualities = zip(*(_trim_ends(seq, qual, front, tail, poly_g, settings)
                                     for seq, qual, front, tail in zip(sequences, qualities,
                                                                       (settings.front1, settings.front2),
                                                                       (settings.tail1, settings.tail2), strict=True)),
                                   strict=True)
    overlap = paired_overlap(*sequences, min_overlap=settings.overlap_min, max_differences=settings.overlap_differences,
                             difference_fraction=settings.overlap_percent / 100)
    if settings.correct_overlap and overlap is not None:
        sequences, qualities = _correct_overlap(sequences, qualities, *overlap)
    if qc is not None:
        qc.add_overlap(sequences, overlap, index, trimming=settings.adapter_filter)
    if settings.adapter_filter and overlap is not None and overlap[0] < 0:
        decisions["adapter_trimmed_bases"] += sum(len(seq) - overlap[1] for seq in sequences)
        decisions["adapter_trimmed_reads"] += 2
        sequences = tuple(seq[:overlap[1]] for seq in sequences)
    if settings.adapter_filter and (settings.adapter1 or settings.adapter2 or settings.adapters):
        shortened = []
        for side, (sequence, adapter) in enumerate(zip(sequences, (settings.adapter1, settings.adapter2), strict=True)):
            end = min(_single_adapter_start(sequence, entry) for entry in (adapter, *settings.adapters))
            if end < len(sequence):
                decisions["adapter_trimmed_reads"] += 1
                decisions["adapter_trimmed_bases"] += len(sequence) - end
                if qc is not None:
                    qc.adapters[side][sequence[end:]] += 1
            shortened.append(sequence[:end])
        sequences = tuple(shortened)
    if settings.poly_x_minimum:
        sequences = tuple(seq[:_poly_x_length(seq, settings.poly_x_minimum)] for seq in sequences)
    if settings.maximum1 or settings.maximum2:
        sequences = tuple(seq[:limit or None]
                          for seq, limit in zip(sequences, (settings.maximum1, settings.maximum2), strict=True))
    qualities = tuple(quality[:len(seq)] for quality, seq in zip(qualities, sequences, strict=True))
    if routing is not None:
        return _route_pair(pair, names, sequences, qualities, decisions, qc, settings, routing)
    result = max(_filter_code(seq, qual, settings) for seq, qual in zip(sequences, qualities, strict=True))
    decisions[FILTER_LABELS[result]] += 2
    if result != 0:
        return ()
    if qc is not None:
        qc.add_filtered(sequences, qualities)
    return tuple(_record(*read) for read in zip(names, sequences, qualities, strict=True))


def _trim_batch(rows, start, poly_g, report_threads, zipped, settings, routing=None):
    from .paired_read_qc import PairedReadQC

    decisions = Counter()
    buffers = (bytearray(), bytearray())
    routed = []
    partial_qc = PairedReadQC(report_threads, track_duplicates=False,
                              collect_batch_hashes=settings.evaluate_duplicates) if report_threads else None
    for index, pair in enumerate(rows, start):
        outcome = _trim_pair(pair, index, poly_g, decisions, partial_qc, settings, routing)
        if routing is None:
            for target, text in zip(buffers, outcome):
                target.extend(text)
        else:
            routed.append(outcome)
    hashes = partial_qc.complete_batch() if partial_qc is not None else None
    result = routed if routing is not None else tuple(
        compress(buffer, compresslevel=settings.compression, mtime=0) if gzip else bytes(buffer)
        for buffer, gzip in zip(buffers, zipped, strict=True))
    return decisions, partial_qc, hashes, result


def _trim_parallel(pairs, destinations, zipped, poly_g, threads, qc, decisions, settings, *, routing=None, writer=None):
    from .paired_read_qc import BATCH_SIZE

    def merge(future):
        counts, partial_qc, hashes, result = future.result()
        decisions.update(counts)
        if qc is not None:
            qc.merge_batch(partial_qc, hashes)
        if writer is None:
            for handle, data in zip(destinations, result, strict=True):
                handle.write(data)
        else:
            for outcome in result:
                writer(outcome)

    report_threads = qc.threads if qc is not None else None
    with ProcessPoolExecutor(max_workers=threads, mp_context=get_context("spawn")) as executor:
        pending = deque()
        index = 0
        while rows := list(islice(pairs, BATCH_SIZE)):
            pending.append(executor.submit(_trim_batch, rows, index, poly_g, report_threads, zipped, settings, routing))
            if len(pending) >= 2 * threads:
                merge(pending.popleft())
            index += len(rows)
        for future in pending:
            merge(future)
        if index == 0 and writer is None:
            for handle, gzip in zip(destinations, zipped, strict=True):
                if gzip:
                    handle.write(compress(b"", compresslevel=settings.compression, mtime=0))


def write_trimmed_pairs(first: Path, second: Path, outputs: tuple[Path, Path],
                        *, limit: int | None = None, report: Path | None = None, threads: int = 1,
                        settings=DEFAULT_TRIM, command_flags=(), routing: FastpOutputs | None = None,
                        keep_paired: bool = False) -> Counter:
    """Write the retained FASTQ pairs and count the decisions for the default PE mode."""
    decisions = Counter()
    products = []
    writer = None
    qc = None
    if report is not None:
        from .paired_read_qc import PairedReadQC

        qc = PairedReadQC(threads, track_duplicates=settings.evaluate_duplicates)
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        sources = [stack.enter_context(FastxFile(str(path))) for path in (first, second)]
        if settings.read_limit:
            limit = min(limit, settings.read_limit) if limit is not None else settings.read_limit
        pairs = islice(zip(*sources, strict=True), limit)
        initial = next(pairs, None)
        poly_g = (initial is not None and initial[0].name.startswith(TWO_COLOR_READS)
                  if settings.poly_g is None else settings.poly_g)
        converted = map(_fastq_pair, chain((initial,), pairs) if initial is not None else pairs)
        if settings.adapter_filter and settings.detect_paired_adapters:
            sample = list(islice(converted, 12_000))
            adapter1 = settings.adapter1 or _detect_single_adapter(pair[0][1] for pair in sample)
            adapter2 = settings.adapter2 or _detect_single_adapter(pair[1][1] for pair in sample)
            settings = replace(settings, adapter1=adapter1, adapter2=adapter2)
            converted = chain(sample, converted)
        if settings.deduplicate:
            def observe_duplicate(molecule):
                if qc is not None:
                    _, bases, qualities = zip(*molecule, strict=True)
                    qc.add_raw(bases, qualities)
                if routing is not None and routing.failed is not None and writer is not None:
                    writer(FastqRoute(failed=tuple(_record(name + b" failed_duplicate", bases, qualities)
                                                  for name, bases, qualities in molecule)))

            converted = _unique_reads(converted, decisions, observe_duplicate)
        zipped = tuple(path.suffix == ".gz" for path in outputs)
        if routing is not None and routing.active:
            with route_fastq_outputs(outputs, routing, settings.compression, keep_paired=keep_paired) as (writer, products):
                if threads > 1 and not (settings.deduplicate and routing.failed is not None):
                    _trim_parallel(converted, (), zipped, poly_g, min(threads, 16), qc, decisions, settings,
                                   routing=routing, writer=writer)
                else:
                    for index, pair in enumerate(converted):
                        writer(_trim_pair(pair, index, poly_g, decisions, qc, settings, routing))
        elif threads > 1:
            destinations = [stack.enter_context(path.open("wb")) for path in outputs]
            _trim_parallel(converted, destinations, zipped, poly_g, min(threads, 16), qc, decisions, settings)
        else:
            destinations = [stack.enter_context(gzip_open(path, "wb", compresslevel=settings.compression)
                                                if gzip else path.open("wb"))
                            for path, gzip in zip(outputs, zipped, strict=True)]
            for index, pair in enumerate(converted):
                for dest, row in zip(destinations, _trim_pair(pair, index, poly_g, decisions, qc, settings)):
                    dest.write(row)
    if qc is not None:
        report.parent.mkdir(parents=True, exist_ok=True)
        command = join(["nextneopi", "native-run", "read-trimming", str(first), str(second), *map(str, outputs),
                        *command_flags])
        data = qc.report(decisions, command)
        _report_products(data, routing, products, decisions)
        write_status(report, data)
    return decisions


def _unique_reads(molecules, decisions, observe_duplicate):
    seen = set()
    for reads in molecules:
        signature = tuple(read[1] for read in reads)
        if signature in seen:
            decisions["duplicate_reads"] += len(reads)
            observe_duplicate(reads)
            continue
        seen.add(signature)
        yield reads


def _report_products(data, routing, products, decisions):
    if routing is not None and routing.active:
        fixed = set(routing.fixed)
        data["nextneopi_fastq_outputs"] = [str(path) for path in products]
        data["nextneopi_split_files"] = [str(path) for path in products if path not in fixed]
        if routing.merged is not None:
            data["merge"] = {"total_merged_pairs": decisions["merged_pairs"]}
        if routing.unpaired1 is not None or routing.unpaired2 is not None or routing.include_unmerged:
            data["filtering_result"]["unpaired_reads"] = decisions["unpaired_reads"]


_SE_ADAPTERS = (b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", b"CTGTCTCTTATACACATCT",
                b"TGGAATTCTCGGGTGCCAAGG")


def _detect_single_adapter(sequences) -> bytes:
    """Infer a frequent 3' adapter seed and extend its supported consensus."""
    sequences = tuple(sequences)
    if not sequences:
        return b""
    width = 10
    candidates = Counter()
    for sequence in sequences:
        for index in range(max(12, len(sequence) - 70), len(sequence) - width + 1):
            seed = sequence[index:index + width]
            if not seed.translate(None, b"ACGT") and len(set(seed)) >= 3:
                candidates[seed] += 1
    minimum = max(10, len(sequences) // 500)
    for adapter in _SE_ADAPTERS:
        if candidates[adapter[:width]] >= minimum:
            return adapter
    for seed, support in candidates.most_common(16):
        if support < minimum:
            break
        tails, contexts = [], set()
        for sequence in sequences:
            index = sequence.find(seed, max(12, len(sequence) - 70))
            if index >= 0:
                tails.append(sequence[index + width:])
                contexts.add(sequence[index - 5:index])
        if len(contexts) < 6 or len(tails) < minimum:
            continue
        consensus = bytearray(seed)
        for offset in range(40):
            bases = Counter(tail[offset] for tail in tails if offset < len(tail))
            if not bases:
                break
            base, count = bases.most_common(1)[0]
            if base not in b"ACGT" or count < 3 or count * 4 < 3 * bases.total():
                break
            consensus.append(base)
            tails = [tail for tail in tails if offset >= len(tail) or tail[offset] == base]
        if len(consensus) >= 16:
            return bytes(consensus)
    return b""


def _single_adapter_start(sequence, adapter):
    if not adapter:
        return len(sequence)
    seed = adapter[:10]
    found = sequence.find(seed)
    while found >= 0:
        overlap = min(len(adapter), len(sequence) - found)
        mismatches = sum(a != b for a, b in zip(sequence[found:found + overlap], adapter[:overlap], strict=True))
        if mismatches <= overlap // 10:
            return found
        found = sequence.find(seed, found + 1)
    for remaining in range(min(len(sequence), len(seed) - 1), 5, -1):
        if sequence[-remaining:] == adapter[:remaining]:
            return len(sequence) - remaining
    return len(sequence)


def write_trimmed_single(source: Path, output: Path, *, report: Path, settings=DEFAULT_TRIM, command_flags=(),
                         routing: FastpOutputs | None = None) -> Counter:
    """Filter single-end reads and write the corresponding fastp-quality fields."""
    from .paired_read_qc import BATCH_SIZE, DuplicateStatistics, ReadStatistics, _adapter_report, ratio

    before, after = ReadStatistics(), ReadStatistics()
    duplicates = DuplicateStatistics() if settings.evaluate_duplicates else None
    packed, adapters, decisions = [], Counter(), Counter()
    adapter_ends = Counter()
    products = []
    route = None

    def observe_raw(bases, qualities):
        before.add(bases, qualities)
        if duplicates is not None:
            packed.append((bases, b""))
        if before.reads % BATCH_SIZE == 0:
            if duplicates is not None:
                duplicates.count_batch(packed)
            packed.clear()
            before.flush()
            after.flush()

    def observe_duplicate(molecule):
        (name, bases, qualities), = molecule
        observe_raw(bases, qualities)
        if route is not None and routing.failed is not None:
            route(FastqRoute(failed=(_record(name + b" failed_duplicate", bases, qualities),)))

    with ExitStack() as streams:
        reads = streams.enter_context(FastxFile(str(source)))
        output.parent.mkdir(parents=True, exist_ok=True)
        target = None
        if routing is not None and routing.active:
            route, products = streams.enter_context(
                route_fastq_outputs((output,), routing, settings.compression, keep_paired=False))
        else:
            target = streams.enter_context(gzip_open(output, "wb", compresslevel=settings.compression)
                                           if output.suffix == ".gz" else output.open("wb"))
        converted = (_fastq_pair((read,)) for read in islice(reads, settings.read_limit or None))
        sample = list(islice(converted, 12_000))
        adapter = b""
        if settings.adapter_filter:
            adapter = settings.adapter1 or _detect_single_adapter(molecule[0][1] for molecule in sample)
        poly_g = (bool(sample) and sample[0][0][0].startswith(tuple(item.encode("ascii") for item in TWO_COLOR_READS))
                  if settings.poly_g is None else settings.poly_g)
        converted = chain(sample, converted)
        if settings.deduplicate:
            converted = _unique_reads(converted, decisions, observe_duplicate)
        library = (adapter, *settings.adapters) if settings.adapter_filter else (b"",)
        for (original,) in converted:
            name, bases, qualities = original
            observe_raw(bases, qualities)
            if settings.umi_loc:
                (name, bases, qualities), = _extract_umi((original,), settings)
            bases, qualities = _trim_ends(bases, qualities, settings.front1, settings.tail1, poly_g, settings)
            end = min(_single_adapter_start(bases, entry) for entry in library)
            if end < len(bases):
                adapters[bases[end:]] += 1
                adapter_ends["adapter_trimmed_reads"] += 1
                adapter_ends["adapter_trimmed_bases"] += len(bases) - end
            if settings.poly_x_minimum:
                end = _poly_x_length(bases[:end], settings.poly_x_minimum)
            if settings.maximum1:
                end = min(end, settings.maximum1)
            sequence, quality = bases[:end], qualities[:end]
            result = _filter_code(sequence, quality, settings)
            decisions[FILTER_LABELS[result]] += 1
            if not result:
                after.add(sequence, quality)
                record = _record(name, sequence, quality)
                if route is not None:
                    route(FastqRoute((record,)))
                else:
                    target.write(record)
            elif route is not None and routing.failed is not None:
                route(FastqRoute(failed=(_failed_record(original, name, sequence, quality, result),)))
    if duplicates is not None:
        duplicates.count_batch(packed)
    before.flush()
    after.flush()
    initial, final = before.report(), after.report()

    def summary(stat, counts):
        result = {key: counts[key] for key in ("total_reads", "total_bases", "q20_bases", "q30_bases")}
        total = result["total_bases"]
        return dict(result, q20_rate=ratio(stat.q20, total), q30_rate=ratio(stat.q30, total),
                    gc_content=ratio(int(stat.gc_by_cycle.sum()), total),
                    read1_mean_length=total // max(1, result["total_reads"]))

    data = {
        "summary": {"fastp_version": "0.24.0", "sequencing": f"single end ({initial['total_cycles']} cycles)",
                    "before_filtering": summary(before, initial), "after_filtering": summary(after, final)},
        "filtering_result": {key: decisions[key] for key in FILTER_LABELS.values()},
        "adapter_cutting": {key: adapter_ends[key] for key in ("adapter_trimmed_reads", "adapter_trimmed_bases")} | {
            "read1_adapter_sequence": adapter.decode("ascii") if adapter else "unspecified",
            "read1_adapter_counts": _adapter_report(adapters),
        },
        "read1_before_filtering": initial,
        "read1_after_filtering": final,
        "command": join(("nextneopi", "native-run", "--in1", str(source), "--out1", str(output), *command_flags)),
    }
    if duplicates is not None:
        data["duplication"] = {"rate": ratio(duplicates.count, initial["total_reads"])}
    if settings.deduplicate:
        data["filtering_result"]["duplicate_reads"] = decisions["duplicate_reads"]
    report.parent.mkdir(parents=True, exist_ok=True)
    _report_products(data, routing, products, decisions)
    write_status(report, data)
    return decisions
