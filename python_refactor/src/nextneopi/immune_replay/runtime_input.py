"""Read pairs once and retain the selected evidence in FASTQ order."""

import logging
import sys
import threading
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from itertools import islice
from multiprocessing import get_context

from .. import immune_clonotypes as engine
from ..immune_seeded_alignment import accelerated_bands
from .runtime_search import build_search

_PHRED = bytes(max(i - 33, 0) for i in range(256))
_worker_search = None


def _pairs(paths, limit):
    with ExitStack() as stack:
        sources = [stack.enter_context(engine.FastxFile(str(p))) for p in paths]
        for i, (a, b) in enumerate(islice(zip(*sources, strict=True), limit)):
            if a.name.removesuffix("/1") != b.name.removesuffix("/2"):
                raise ValueError("Clonotype FASTQ mates have different names")
            if a.quality is None or b.quality is None:
                raise ValueError(
                    "Paired MiXCR input must contain FASTQ qualities on both ends"
                )
            if (
                not a.quality.isprintable()
                or not b.quality.isprintable()
                or " " in a.quality
                or " " in b.quality
            ):
                raise ValueError("Invalid FASTQ Phred+33 quality")
            yield (
                i,
                a.sequence,
                a.quality.encode("ascii").translate(_PHRED),
                b.sequence,
                b.quality.encode("ascii").translate(_PHRED),
            )


def _target(result):
    """The suffix fixes the end even when the CDR3 occurs more than once."""
    side = result.direct_target
    t = result.targets[side]
    mate = result.targets[1 - side] if len(result.targets) > 1 else None
    _, _, cdr3, quality, _, names, _ = result.role.direct
    start = len(t.sequence) - len(result.suffix[1]) - len(cdr3)
    if (
        start < 0
        or t.sequence[start : start + len(cdr3)] != cdr3
        or bytes(t.quality[start : start + len(cdr3)]) != quality
    ):
        raise ValueError("Invalid direct target coordinates")
    hits = tuple(
        (kind, gene.name, int(score))
        for kind, rows in zip("VJ", result.lane[:2], strict=True)
        for gene, _, _, score in rows
    )
    spans = tuple(
        (kind, gene.name, hit.r0, hit.r1)
        for kind, rows in zip("VJ", result.lane[:2], strict=True)
        for gene, a, b, _ in rows
        for hit in (a, b)
        if hit is not None
    )
    paths = tuple(
        (kind, gene.name, i == side, hit.r0, hit.r1, hit.q0, hit.q1, hit.path)
        for kind, rows in zip("VJ", result.lane[:2], strict=True)
        for gene, a, b, _ in rows
        for i, hit in enumerate((a, b))
        if hit is not None
    )
    j = next(h[1 + side] for h in result.lane[1] if h[0].name == dict(names)["J"])
    return (
        t.sequence,
        bytes(t.quality),
        start,
        mate.sequence if mate else "",
        bytes(mate.quality) if mate else b"",
        hits + result.constant_scores,
        j.q1 if j else None,
        spans,
        paths,
    )


def _init(reference, preset):
    global _worker_search
    panel = engine.GermlinePanel(reference, preset)
    panel.recover_rna_support = True
    _worker_search = build_search(panel, preset, reference)


@accelerated_bands()
def _classify(chunk, search=None):
    from .runtime_extend import extend

    search = search or _worker_search
    direct, partial, extensions = [], [], []
    metadata, suffixes = {}, {}
    stats = Counter()
    observed = engine.AssemblyCounts()
    for args in chunk:
        i = args[0]
        result = search.inspect(*args, stats=observed)
        role = result.role
        if role and role.direct:
            direct.append(role.direct)
            suffixes[i] = result.suffix
            metadata[i] = _target(result)
        elif role and role.parts:
            partial.append((role, result.context))
            stats.update(r[2] for r in role.parts)
        elif result.reason == "terminal":
            stats["terminal"] += 1
            extension = extend(
                search.survey.pan, result, *args, stats=stats, evidence=metadata
            )
            if extension:
                extensions.append(extension)
    for end, counts in observed.read_trimming.items():
        for k, n in counts.items():
            stats[end, k] = n
    stats["pairs"] = len(chunk)
    return [(direct, partial, extensions, metadata, suffixes, stats)]


def _batches(pairs):
    while batch := list(islice(pairs, 1024)):
        yield batch


def pool_context():
    if sys.platform == "linux" and threading.active_count() == 1:
        return get_context("fork")
    return get_context("spawn")


def collect(paths, search, workers):
    panel, preset = search.survey.pan, search.preset
    chunks = _batches(_pairs(paths, preset.read_limit))
    direct, parts, extensions = [], [], []
    metadata, suffixes, stats = {}, {}, Counter()
    with ExitStack() as stack:
        if workers == 1:
            output = (_classify(chunk, search)[0] for chunk in chunks)
        else:
            pool = stack.enter_context(
                ProcessPoolExecutor(
                    max_workers=workers,
                    mp_context=pool_context(),
                    initializer=_init,
                    initargs=(panel.reference, preset),
                )
            )
            output = engine._ordered_read_chunks(chunks, pool, workers, task=_classify)
        for d, p, e, m, s, counts in output:
            direct.extend(d)
            parts.extend(p)
            extensions.extend(e)
            metadata.update(m)
            suffixes.update(s)
            before = stats["pairs"]
            stats.update(counts)
            if before // 500000 < stats["pairs"] // 500000:
                logging.getLogger(__name__).info(
                    "RNA pairs classified: %d", stats["pairs"]
                )
    return direct, parts, extensions, metadata, suffixes, stats
