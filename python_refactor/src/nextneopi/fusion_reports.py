"""Publish fusion-junction peptides with supplied or locally generated binding scores."""

import csv
from itertools import groupby
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

from pysam import FastxFile

from .peptide_properties import HYDROPATHY


_BASE = ("Fusion", "Gene1", "Gene2", "Breakpoint1", "Breakpoint2")
_EVIDENCE = ("Split_Reads1", "Split_Reads2", "Discordant_Reads", "Closest_Breakpoint1", "Closest_Breakpoint2")
_SCORE_TAIL = ("Rank", "Event_Type", "Stop_Codon", "Confidence")
_TPM = ("Gene1_TPM", "Gene2_TPM", "Avg_TPM", "HLA_TPM")


def _score_table(path: Path | None, *, require_best_allele: bool = False):
    scores = {}
    if path is None:
        return scores
    with path.open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"peptide", "allele", "rank"}
        if not required <= set(reader.fieldnames or ()):
            raise ValueError(f"Fusion score table must have peptide, allele and rank columns: {path}")
        if require_best_allele and "best_allele" not in reader.fieldnames:
            raise ValueError("NeoFuse class II requires the scorer's best_allele column")
        for row in reader:
            key = row["peptide"], row["allele"].removeprefix("HLA-")
            affinity = row.get("affinity")
            value = (None if affinity in (None, "", "NA") else float(affinity), float(row["rank"]))
            if not all(isfinite(item) and item >= 0 for item in value if item is not None):
                raise ValueError(f"Invalid binding score for {key!r} in {path}")
            marker = (row.get("best_allele") or "").strip().lower() if require_best_allele else ""
            if marker not in ("", "0", "1", "false", "true"):
                raise ValueError(f"Invalid best_allele marker for {key!r}")
            best = marker in ("1", "true")
            previous = scores.setdefault(key, (*value, affinity, row["rank"], best))
            if previous[:2] != value or previous[-1] != best:
                raise ValueError(f"Conflicting binding scores for {key!r} in {path}")
    return scores


def _alleles(path: Path):
    calls = {"I": [], "II": []}
    for line in path.read_text(encoding="utf-8").splitlines():
        allele = line.strip()
        if allele:
            mhc = "I" if allele.removeprefix("HLA-").partition("*")[0] in {"A", "B", "C", "E", "F", "G"} else "II"
            if allele not in calls[mhc]:
                calls[mhc].append(allele)
    return calls


def _junction_peptides(proteins: Path, lengths: tuple[int, ...]):
    peptides = {}
    with FastxFile(str(proteins)) as translated:
        for entry in translated:
            fusion_id, _, frame, stop, suffix = entry.name.rsplit("|", 4)
            boundary = int(suffix.removeprefix("junction_aa="))
            sequence = entry.sequence.upper()
            for length in lengths:
                start_at = max(0, boundary - length + 1)
                stop_at = len(sequence) - length + 1
                if frame == "in-frame":
                    stop_at = min(boundary, stop_at)
                for start in range(start_at, stop_at):
                    peptide = sequence[start:start + length]
                    if set(peptide) <= HYDROPATHY.keys():
                        peptides.setdefault((fusion_id, peptide, frame, stop), None)
    return peptides


def _expression_value(expression: dict[str, str], gene: str, *, fallback: str = "") -> str:
    value = expression.get(gene, expression.get(fallback, "NA"))
    return "NA" if value in {"0", "NA"} else format(float(value), ".2f")


def _fusion_gene_expression(expression: dict[str, str], gene: str, *, fallback: str = "") -> str:
    if "," in gene:
        return "NA"
    return _expression_value(expression, gene.partition("(")[0], fallback=fallback)


def _has_usable_scores(peptides, alleles, predictions, *, require_affinity: bool) -> bool:
    normalized_alleles = {allele.removeprefix("HLA-") for allele in alleles}
    if not peptides or not normalized_alleles:
        return True
    sequences = {peptide for _, peptide, _, _ in peptides}
    return any(peptide in sequences and allele in normalized_alleles and (not require_affinity or affinity is not None)
               for (peptide, allele), (affinity, *_) in predictions.items())


def _genomic_breakpoint(position: str, closest: str) -> str:
    if closest in ("", ".") or "(" in closest:
        return closest
    chromosome, coordinate = position.rsplit(":", 1)
    nearby_chromosome, nearby_coordinate = closest.rsplit(":", 1)
    if chromosome != nearby_chromosome:
        return closest
    return f"{closest}({abs(int(coordinate) - int(nearby_coordinate))})"


def _candidate_rows(peptides, alleles):
    return ((entry, allele) for entry in peptides for allele in alleles)


def _neofuse_rows(mhc, peptides, alleles, predictions, events, require_scores):
    if not alleles:
        return
    order = {fusion: i for i, fusion in enumerate(events)}

    def batch(record):
        return str(len(record[1])), order[record[0]]

    best_alleles = {}
    if mhc == "II":
        for (peptide, allele), score in predictions.items():
            if score[-1]:
                best_alleles.setdefault(peptide, []).append(allele)
        case_alleles = {allele.removeprefix("HLA-") for allele in alleles}

    for _, items in groupby(sorted(peptides, key=batch), key=batch):
        group = tuple(items)
        if mhc == "I":
            for allele in alleles:
                for entry in group:
                    score = predictions.get((entry[1], allele.removeprefix("HLA-")))
                    if require_scores and (score is None or score[0] is None):
                        raise ValueError("NeoFuse class I requires affinity for every peptide and allele")
                    yield entry, allele
        else:
            for entry in group:
                peptide = entry[1]
                best = best_alleles.get(peptide, ())
                if len(best) != 1:
                    raise ValueError(f"NeoFuse class II requires one scorer-marked best allele per peptide, got {len(best)}")
                if best[0] not in case_alleles:
                    raise ValueError(f"NeoFuse class II best allele {best[0]!r} is absent from the case HLA list")
                yield entry, best[0]


def write_fusion_reports(breakpoints: Path, proteins: Path, hla: Path, tpm: Path, products: tuple[Path, ...], *,
                         scores: Path | None = None, max_rank: float = 2, max_affinity: float = 500,
                         class_i: tuple[int, ...] = (8, 9, 10, 11),
                         class_ii: tuple[int, ...] = tuple(range(15, 26)), require_scores: bool = False,
                         neofuse_layout: bool = False, scorer_image: Path | None = None,
                         intra_op_threads: int = 1) -> None:
    """Write fusion reports from scored peptide and HLA pairs.

    NeoFuse layout uses input event order and the supplied score text. Its
    score TSV must mark the predictor-selected class II winner for each
    peptide with best_allele=true (or 1). Other rows may be unmarked.
    """
    with breakpoints.open(newline="", encoding="utf-8") as source:
        events = {row["fusion_id"]: row for row in csv.DictReader(source, delimiter="\t")}
    with tpm.open(newline="", encoding="utf-8") as source:
        expression = {row["Geneid"]: row["TPM"] for row in csv.DictReader(source, delimiter="\t")}
    calls = _alleles(hla)
    layout = tuple((mhc, _junction_peptides(proteins, lengths))
                   for mhc, lengths in (("I", class_i), ("II", class_ii)))
    need_winners = bool(neofuse_layout and calls["II"] and layout[1][1])
    if scorer_image is None:
        predictions = _score_table(scores, require_best_allele=need_winners)
    else:
        if scores is not None:
            raise ValueError("Choose either a supplied fusion score table or a NeoFuse image")
        if not neofuse_layout:
            raise ValueError("Local NeoFuse scoring requires the neofuse report layout")
        from .fusion_scoring import write_fusion_scores

        with TemporaryDirectory(dir=products[0].parent, prefix=".scores-") as directory:
            generated = Path(directory) / "scores.tsv"
            write_fusion_scores(proteins, hla, scorer_image, generated, class_i=class_i, class_ii=class_ii,
                                intra_op_threads=intra_op_threads)
            predictions = _score_table(generated, require_best_allele=need_winners)
        require_scores = True
    if require_scores:
        for mhc, peptides in layout:
            if not _has_usable_scores(peptides, calls[mhc], predictions, require_affinity=mhc == "I"):
                raise ValueError(f"MHC class {mhc} has fusion candidates but no usable binding scores. "
                                 "Set paths.fusion_binding_scores to a TSV with matching peptide and allele values.")
    if neofuse_layout:
        report_rows = {mhc: tuple(_neofuse_rows(mhc, peptides, calls[mhc], predictions, events, require_scores))
                       for mhc, peptides in layout}
    else:
        report_rows = {mhc: _candidate_rows(peptides, calls[mhc]) for mhc, peptides in layout}
    for (mhc, _), filtered, unfiltered in zip(layout, products[::2], products[1::2], strict=True):
        class_one = mhc == "I"
        affinity_header = ("IC50",) if class_one else ()
        filtered_evidence = _EVIDENCE if class_one else (*_EVIDENCE[:2], "Disco_Reads", *_EVIDENCE[3:])
        with (filtered.open("w", newline="", encoding="utf-8") as passed,
              unfiltered.open("w", newline="", encoding="utf-8") as all_rows):
            keep = csv.writer(passed, delimiter="\t", lineterminator="\n")
            all_candidates = csv.writer(all_rows, delimiter="\t", lineterminator="\n")
            columns = ("Fusion_Peptide", *affinity_header, *_SCORE_TAIL)
            keep.writerow((*_BASE, *filtered_evidence, "HLA_Type", *columns, *_TPM))
            all_candidates.writerow((*_BASE, *_EVIDENCE, "HLA_type", *columns))
            event_fields = {}
            for (fusion_id, peptide, frame, stop), allele in report_rows[mhc]:
                if fusion_id not in event_fields:
                    row = events[fusion_id]
                    closest1, closest2 = row["genomic_breakpoint1"], row["genomic_breakpoint2"]
                    if neofuse_layout:
                        closest1 = _genomic_breakpoint(row["breakpoint1"], closest1)
                        # NeoFuse assigns its first genomic endpoint to both class-I columns.
                        closest2 = closest1 if class_one else _genomic_breakpoint(row["breakpoint2"], closest2)
                    prefix = (f"{row['gene1']}-{row['gene2']}", row["gene1"], row["gene2"],
                              row["breakpoint1"], row["breakpoint2"], row["split_reads1"], row["split_reads2"],
                              row["discordant_mates"], closest1, closest2)
                    gene_tpm = tuple(_fusion_gene_expression(expression, row[f"gene{i}"],
                                                           fallback=row[f"gene_id{i}"]) for i in (1, 2))
                    average = format(sum(map(float, gene_tpm)) / 2, ".2f") if "NA" not in gene_tpm else "NA"
                    event_fields[fusion_id] = prefix, gene_tpm, average, row["confidence"]
                prefix, gene_tpm, average, confidence = event_fields[fusion_id]
                event_type = "Fusion" if frame == "in-frame" else "Fusion-out-of-frame"
                normalized = allele.removeprefix("HLA-")
                reported_allele = f"HLA-{normalized}" if class_one else normalized
                affinity, rank, affinity_text, rank_text, _ = predictions.get(
                    (peptide, normalized), (None, None, "NA", "NA", False),
                )
                affinity_value = (affinity_text if neofuse_layout else affinity) if affinity is not None else "NA"
                rank_value = (rank_text if neofuse_layout else rank) if rank is not None else "NA"
                values = (*prefix, reported_allele, peptide, *((affinity_value,) if class_one else ()),
                          rank_value, event_type, stop, confidence)
                all_candidates.writerow(values)
                if rank is not None and rank <= max_rank and (
                        not class_one or affinity is not None and affinity <= max_affinity):
                    hla_tpm = _expression_value(expression, f"HLA-{normalized.partition('*')[0]}")
                    keep.writerow((*values, *gene_tpm, average, hla_tpm))
