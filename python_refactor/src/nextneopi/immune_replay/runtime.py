"""Paired human RNA assembly and annotation for the native pipeline."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import replace
from itertools import chain

from .. import immune_clonotypes as engine
from ..immune_seeded_alignment import accelerated_bands
from . import runtime_counts, runtime_input, runtime_join, runtime_search
from .runtime_search_engine import library_id

VERSION = "paired-rna-v1"


def supports(panel, preset, merge_cluster_counts):
    """Keep explicitly customized aligners, libraries and cluster policies intact."""
    if not panel.check_rna_seeds or merge_cluster_counts or panel.anchor_screen_enabled:
        return False
    if replace(preset, read_limit=None) != engine.load_clonotype_preset("rna-seq"):
        return False
    try:
        library_id(panel.reference, preset.library_name)
    except (KeyError, ValueError):
        return False
    return True


@accelerated_bands()
def resolve(reads, panel, workers, stats):
    preset = panel.preset
    panel.recover_rna_support = True
    search = runtime_search.build_search(panel, preset, panel.reference)
    direct, parts, extensions, evidence, suffixes, info = runtime_input.collect(
        reads, search, workers
    )
    stats.input_bundles = info["pairs"]
    stats.v_partial, stats.j_partial = info["V"], info["J"]
    for key, value in info.items():
        if isinstance(key, tuple):
            end, name = key
            stats.read_trimming.setdefault(end, Counter())[name] = value
    for key in ("extended_v", "extended_j", "extended_v_bases", "extended_j_bases"):
        setattr(stats, key, info[key])
    stats.extension_only = info["terminal"]
    stats.extension_candidates = stats.extension_attempts = info["terminal"]
    first, second = runtime_join.assemble(
        parts, panel, preset, search, evidence=evidence
    )
    stats.overlaps_by_round = [len(first), len(second)]
    stats.partial_rounds_executed = 2
    stats.complete = len(direct)
    details = {
        "engine": VERSION,
        "input_pairs": info["pairs"],
        "direct": len(direct),
        "partial_sources": len(parts),
        "joins": stats.overlaps_by_round,
        "extensions": len(extensions),
    }
    del parts, search
    clones = {}
    counts, metrics = runtime_counts.calculate(
        chain(direct, first, second, extensions),
        suffixes,
        panel,
        preset,
        clones=clones,
        evidence=evidence,
        stats=stats,
    )
    details.update(metrics)
    q = metrics["quality"]
    stats.direct_junctions = q["records"] - stats.rescued_junctions
    stats.record("assembled", q["kept_reads"], q["kept"])
    stats.record("contig_inputs", q["kept_reads"], q["kept"])
    items = [
        (locus, seq, clones[locus, seq], count)
        for (locus, seq), count in counts.items()
    ]
    items.sort(
        key=lambda row: (row[3], row[1].translate(engine._CLONE_NUCLEOTIDE_ORDER)),
        reverse=True,
    )
    return [(*row, None, i) for i, row in enumerate(items)], details


@accelerated_bands()
def write(
    reads,
    panel,
    workers,
    stats,
    assembly_counts,
    analysis_report,
    output,
    prefix,
    template,
    force_overwrite,
):
    """Annotate the final keys. Never filter or split the accepted counts twice."""
    stats = stats or engine.AssemblyCounts()
    retained, details = resolve(reads, panel, workers, stats)
    if analysis_report is not None:
        analysis_report["paired_rna"] = details
    with ExitStack() as stack:
        pool = None
        if workers > 1 and len(retained) >= 4:
            pool = stack.enter_context(
                ProcessPoolExecutor(
                    max_workers=workers,
                    mp_context=runtime_input.pool_context(),
                    initializer=engine._initialize_read_worker,
                    initargs=(panel.reference, panel.preset, False, False, False, True),
                )
            )
        reports = engine._export_retained(
            retained,
            panel,
            panel.preset,
            False,
            workers,
            stats,
            pool,
            assembly_counts,
            analysis_report,
            output,
            prefix,
            template,
            force_overwrite,
            verify_keys=True,
        )

    if assembly_counts is not None:
        # Both V and J can be partial on the same source. Merged observations
        # have already been counted among those input sources.
        evidence = assembly_counts["evidence"]
        evidence["partial_sources"] = details["partial_sources"]
        evidence["no_junction_or_partial"] = (
            stats.input_bundles
            - stats.complete
            - details["partial_sources"]
            - stats.extension_only
        )
    if analysis_report is not None:
        analysis_report["clustering"].update(
            native_method="ordered_poisson_strict_tail",
            specific_mutation_probability=None,
            specific_mutation_probability_source="not used",
        )
    return reports
