"""Render pVACseq candidate reports from saved model replies."""

import csv
from collections.abc import Mapping
from dataclasses import dataclass, field
from gzip import open as gzip_open
from itertools import takewhile
from math import inf
from pathlib import Path
import re
from statistics import median
from tempfile import NamedTemporaryFile

from yaml import safe_load


NA = "NA"
IC50 = "IC50 Score"
PERCENTILE = "Percentile"
PRESENTATION = "MHCflurryEL Presentation"
PROCESSING = "MHCflurryEL Processing"
EVIDENCE = {
    "Tumor DNA Depth": "tdna_depth", "Tumor DNA VAF": "tdna_vaf",
    "Tumor RNA Depth": "trna_depth", "Tumor RNA VAF": "trna_vaf",
    "Normal Depth": "normal_depth", "Normal VAF": "normal_vaf",
    "Gene Expression": "gene_expression", "Transcript Expression": "transcript_expression",
}
ANNOTATION = {
    "Chromosome": "chromosome_name", "Start": "start", "Stop": "stop", "Reference": "reference",
    "Variant": "variant", "Transcript": "transcript_name", "Transcript Support Level": "transcript_support_level",
    "Transcript Length": "transcript_length", "Biotype": "biotype", "Ensembl Gene ID": "ensembl_gene_id",
    "Variant Type": "variant_type", "Mutation": "amino_acid_change", "Protein Position": "protein_position",
    "Gene Name": "gene_name", "HGVSc": "hgvsc", "HGVSp": "hgvsp",
}
BASE_FIELDS = (
    *ANNOTATION, "HLA Allele", "Peptide Length", "Sub-peptide Position", "Mutation Position",
    "MT Epitope Seq", "WT Epitope Seq",
    "Best MT IC50 Score Method", "Best MT IC50 Score", "Corresponding WT IC50 Score", "Corresponding Fold Change",
    "Best MT Percentile Method", "Best MT Percentile", "Corresponding WT Percentile",
    *EVIDENCE, "Median MT IC50 Score", "Median WT IC50 Score", "Median Fold Change", "Median MT Percentile",
    "Median WT Percentile",
)
METHOD_NAMES = {
    "ann": "NetMHC", "netmhcpan": "NetMHCpan", "netmhcpan_el": "NetMHCpanEL",
    "smmpmbec": "SMMPMBEC", "smm": "SMM", "netmhccons": "NetMHCcons", "pickpocket": "PickPocket",
    "netmhciipan_ba": "NetMHCIIpan", "netmhciipan_el": "NetMHCIIpanEL", "nn_align": "NNalign",
    "smm_align": "SMMalign", "mhcflurry": "MHCflurry", "MHCflurry": "MHCflurry",
    "MHCnuggetsI": "MHCnuggetsI", "MHCnuggetsII": "MHCnuggetsII",
    "BigMHC_EL": "BigMHC_EL", "BigMHC_IM": "BigMHC_IM", "DeepImmuno": "DeepImmuno",
}
NON_AFFINITY = {"NetMHCpanEL", "NetMHCIIpanEL", "BigMHC_EL", "BigMHC_IM", "DeepImmuno"}
NO_PERCENTILE = {"BigMHC_EL", "BigMHC_IM", "DeepImmuno"}
SPLICE_INDEX_FIELDS = ("Index", "index", "fasta_index", "sequence_id", "junction_index", "junction_id", "id")
SPLICE_RELEASE_ANNOTATION = {
    **{field: ANNOTATION[field] for field in ("Chromosome", "Start", "Stop", "Reference", "Variant")},
    "Junction": "name", "Junction Start": "junction_start", "Junction Stop": "junction_stop",
    "Junction Score": "score", "Junction Anchor": "anchor", "Transcript": "transcript_name",
    "Transcript Support Level": "transcript_support_level", "Biotype": "biotype", "Ensembl Gene ID": "gene_name",
    "Variant Type": "variant_type", "Amino Acid Change": "amino_acid_change", "Gene Name": "gene_name",
    "HGVSc": "hgvsc", "HGVSp": "hgvsp", "WT Protein Length": "wt_protein_length",
    "ALT Protein Length": "alt_protein_length", "Frameshift Event": "frameshift_event",
}


@dataclass(slots=True)
class PeptideReply:
    sequence: str
    allele: str
    model_values: dict[str, dict] = field(default_factory=dict)


def _model_name(method):
    token = method.split("-", 1)[0]
    if token in METHOD_NAMES:
        return METHOD_NAMES[token]
    folded = token.casefold()
    aliases = {"netmhciipan": "NetMHCIIpan", "deep_immuno": "DeepImmuno", "bigmhc_im": "BigMHC_IM",
               "bigmhc_el": "BigMHC_EL", "mhcnuggets_i": "MHCnuggetsI", "mhcnuggets_ii": "MHCnuggetsII"}
    if folded in aliases:
        return aliases[folded]
    for tag, model in METHOD_NAMES.items():
        if tag.casefold() == folded:
            return model
    raise ValueError(f"Unrecognized pVAC predictor method {method!r}")


def _columns(method, flurry_state):
    name = _model_name(method)
    columns = {}
    if name == "MHCflurry" and flurry_state in {"both", "EL_only"}:
        columns = {
            (PROCESSING, "Score"): "mhcflurry_processing_score",
            (PRESENTATION, "Score"): "mhcflurry_presentation_score",
            (PRESENTATION, PERCENTILE): "mhcflurry_presentation_percentile",
        }
        if flurry_state == "EL_only":
            return columns
    if name in NON_AFFINITY:
        source = {"DeepImmuno": "immunogenicity", "BigMHC_EL": "BigMHC_EL", "BigMHC_IM": "BigMHC_IM"}.get(name, "score")
        columns[name, "Score"] = source
    else:
        columns[name, IC50] = "ic50"
    if name not in NO_PERCENTILE:
        columns[name, PERCENTILE] = "percentile"
    return columns


def _measurements(raw, columns):
    values = {}
    for (name, metric), column in columns.items():
        if column == "percentile":
            value = raw.get("percentile", raw.get("percentile_rank", raw.get("rank")))
        elif name == "NetMHCIIpanEL" and column == "score":
            value = raw.get("score")
            if value in (None, ""):
                value = raw.get("ic50")
        else:
            value = raw[column]
        values[name, metric] = NA if value in (None, "", "None", NA) else float(value)
    return values


def _splice_measurements(raw, columns):
    aliases = {
        "ic50": ("IC50", "IC50 Score", "affinity", "affinity_nM"),
        "percentile": ("Percentile", "percentile_rank", "rank", "%Rank"),
        "score": ("Score", "prediction_score"),
        "immunogenicity": ("immunogenicity_score", "DeepImmuno"),
    }
    supplied = dict(raw)
    for _, column in columns.items():
        if supplied.get(column) in (None, ""):
            supplied[column] = next((raw[name] for name in aliases.get(column, ()) if raw.get(name) not in (None, "")), None)
    return _measurements(supplied, columns)


def _reply_rows(paths, prefix, flurry_state, method_columns, *, splice=False):
    pattern = re.compile(rf"^{re.escape(prefix)}\.(\w+(?:-\d+(?:\.\d+)*)?)\.")
    for path in paths:
        name_match = pattern.match(path.name)
        tagged_method = name_match[1] if name_match else None
        if tagged_method:
            try:
                method_columns.setdefault(tagged_method, _columns(tagged_method, flurry_state))
            except ValueError:
                if not splice:
                    raise
                tagged_method = None
        elif not splice:
            raise ValueError(f"Predictor reply does not begin with the sample name and method: {path.name!r}")
        opener = gzip_open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            for raw in reader:
                method = tagged_method or (raw.get("method") or raw.get("Method") or raw.get("algorithm") if splice else None)
                if not method:
                    raise ValueError(f"Predictor reply does not identify a supported method: {path.name!r}")
                if method not in method_columns:
                    method_columns[method] = _columns(method, flurry_state)
                columns = method_columns[method]
                allele = (raw.get("allele") or raw.get("HLA Allele") or raw.get("mhc")) if splice else raw["allele"]
                if not allele:
                    raise ValueError(f"Missing HLA allele in {path}")
                if "Warning: Potential DNA sequence(s)" in allele:
                    continue
                sequence = (raw.get("peptide") or raw.get("sequence") or raw.get("Epitope Seq")) if splice else raw["peptide"]
                position = int(raw.get("start") or raw.get("position") or 1) if splice else int(raw["start"])
                if not sequence:
                    raise ValueError(f"Missing predicted peptide in {path}")
                if raw.get("core_peptide") and raw.get("end") and int(raw["end"]) - position == 8:
                    core = sequence.find(raw["core_peptide"])
                    position -= max(core, 0) if splice else core
                values = _splice_measurements(raw, columns) if splice else _measurements(raw, columns)
                if splice:
                    label = raw.get("seq_num") or raw.get("sequence_number") or raw.get("sequence_id") or raw.get("id")
                    if not label:
                        raise ValueError(f"Missing sequence identifier in {path}")
                    label = int(label) if label.isdecimal() else label
                else:
                    label = int(raw["seq_num"])
                yield method, label, allele, sequence, position, values


def _read_replies(paths, labels, prefix, flurry_state):
    mutant, wildtype, method_columns = {}, {}, {}
    for method, label_id, allele, sequence, position, values in _reply_rows(
            paths, prefix, flurry_state, method_columns):
        # Predictors can spell the same HLA differently. Keep the first reply's
        # display name and use the shared allele name for joining scores.
        allele_key = allele.removeprefix("HLA-")
        if re.fullmatch(r"[ABC]\*\d{4}", allele_key):
            allele_key = f"{allele_key[:-2]}:{allele_key[-2:]}"
        for label in labels[label_id] or ():
            kind, index = label.split(".", 1)
            group = index, allele_key, len(sequence)
            if kind == "MT":
                key = group, position
                if key not in mutant:
                    mutant[key] = PeptideReply(sequence, allele)
                peptide = mutant[key]
            elif kind == "WT":
                positions = wildtype.setdefault(group, {})
                if position not in positions:
                    positions[position] = PeptideReply(sequence, allele)
                peptide = positions[position]
                peptide.sequence = sequence
            else:
                raise ValueError(f"Unrecognized pVACseq sequence label {label!r}")
            peptide.model_values[method] = values
    return mutant, wildtype, dict(sorted(method_columns.items()))


def _consecutive(left, right):
    return sum(1 for _ in takewhile(lambda pair: pair[0] == pair[1], zip(left, right)))


def _match_mutants(mutant, wildtype, annotations):
    matches = {}
    previous = {}
    counts = {}
    for group, _ in mutant:
        counts[group] = counts.get(group, 0) + 1
    for (group, position), peptide in sorted(mutant.items(), key=lambda entry: entry[0][1]):
        index, _, _ = group
        variant = annotations[index]["variant_type"]
        candidates = wildtype.get(group, {})
        same_position = candidates.get(position)
        paired_position, reverse = position, False
        old = previous.get(group)
        if variant in {"inframe_ins", "inframe_del"}:
            if old is not None and old[0] == position - 1 and old[2]:
                paired_position, reverse = old[1] + 1, True
            elif same_position is not None and same_position.sequence != peptide.sequence:
                alternate = position + len(candidates) - counts[group]
                other = candidates.get(alternate)
                if other is not None:
                    left = _consecutive(peptide.sequence, same_position.sequence)
                    right = _consecutive(peptide.sequence[::-1], other.sequence[::-1])
                    if right > left:
                        paired_position, reverse = alternate, True
        previous[group] = position, paired_position, reverse
        partner = candidates.get(paired_position)
        if partner is None:
            continue
        differences = [str(i) for i, (mt, wt) in enumerate(zip(peptide.sequence, partner.sequence), 1) if mt != wt]
        if len(peptide.sequence) - len(differences) >= (len(peptide.sequence) + 1) // 2:
            matches[group, position] = partner, ", ".join(differences) if differences else NA
    return matches


def _summary(mt_values, wt_values, metric):
    mutant = [(value, method) for method, scores in mt_values.items()
              for (_, column), value in scores.items() if column == metric and value != NA]
    wildtype = [(value, name) for name, scores in wt_values.items()
                for (_, column), value in scores.items() if column == metric and value != NA]
    wt_median = median(v for v, _ in wildtype) if wildtype else NA
    if not mutant:
        return NA, NA, NA, NA, wt_median
    best, method = min(mutant)
    return (best, _model_name(method), min((v for v, name in wildtype if name == method), default=NA),
            median(v for v, _ in mutant), wt_median)


def _rounded(number):
    return number if number == NA else round(number, 3)


def _fold_change(wildtype, mutant):
    if wildtype == NA or mutant == NA:
        return NA
    return round(wildtype / mutant, 3) if mutant else inf


def _row(index, position, sample, annotations, mutant, partner, mutation, columns):
    wt_values = partner.model_values if partner else {}
    mt_values = mutant.model_values
    best, best_method, wt_best, med, wt_med = _summary(mt_values, wt_values, IC50)
    pct, pct_method, wt_pct, med_pct, wt_med_pct = _summary(mt_values, wt_values, PERCENTILE)
    result = {name: annotations[key] for name, key in ANNOTATION.items()}
    for name, key in EVIDENCE.items():
        value = annotations.get(key, "")
        result[name] = _rounded(float(value)) if value not in ("", NA) and not key.endswith("_depth") else value
    result.update({
        "HLA Allele": mutant.allele, "Peptide Length": len(mutant.sequence), "Sub-peptide Position": position,
        "Mutation Position": mutation, "MT Epitope Seq": mutant.sequence, "WT Epitope Seq": partner.sequence if partner else NA,
        "Best MT IC50 Score Method": best_method, "Best MT IC50 Score": _rounded(best),
        "Corresponding WT IC50 Score": _rounded(wt_best), "Corresponding Fold Change": _fold_change(wt_best, best),
        "Best MT Percentile Method": pct_method, "Best MT Percentile": _rounded(pct),
        "Corresponding WT Percentile": _rounded(wt_pct), "Median MT IC50 Score": _rounded(med),
        "Median WT IC50 Score": _rounded(wt_med), "Median Fold Change": _fold_change(wt_med, med),
        "Median MT Percentile": _rounded(med_pct), "Median WT Percentile": _rounded(wt_med_pct), "Index": index,
    })
    if sample is not None:
        result["Sample Name"] = sample
    for method, measurements in columns.items():
        for name, metric in measurements:
            result[f"{name} WT {metric}"] = wt_values.get(method, {}).get((name, metric), NA)
            result[f"{name} MT {metric}"] = mt_values.get(method, {}).get((name, metric), NA)
    return result


def write_scored_chunk(predictions, variants, key, output, sample, *, flurry_state=None, sample_column=False):
    """Join saved predictor rows with the peptide-key map and variant TSV."""
    with Path(variants).open(newline="") as source:
        annotations = {}
        for row in csv.DictReader(source, delimiter="\t"):
            index = row["index"]
            if index in annotations:
                raise ValueError(f"Duplicate pVACseq annotation index {index!r}")
            annotations[index] = row
    with Path(key).open() as source:
        labels = safe_load(source)
    mutant, wildtype, columns = _read_replies(map(Path, predictions), labels, sample, flurry_state)
    matches = _match_mutants(mutant, wildtype, annotations)
    fields = [*BASE_FIELDS, *(f"{name} {state} {metric}" for values in columns.values()
                              for name, metric in values for state in ("WT", "MT"))]
    if sample_column:
        fields.append("Sample Name")
    fields.append("Index")
    output = Path(output)
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for (group, position), peptide in mutant.items():
                index, _, _ = group
                partner, mutation = matches.get((group, position), (None, NA))
                if partner is None or partner.sequence != peptide.sequence:
                    writer.writerow(_row(index, position, sample if sample_column else None, annotations[index],
                                         peptide, partner, mutation, columns))
            stream.close()
            temporary.replace(output)
        finally:
            temporary.unlink(missing_ok=True)


def _splice_annotations(path):
    if path is None:
        return {}
    annotations = {}
    with Path(path).open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source, delimiter="\t")
        headers = {re.sub(r"\W+", "_", key.strip().lower()): key for key in reader.fieldnames or ()}
        identifier = next((headers[name.lower()] for name in SPLICE_INDEX_FIELDS if name.lower() in headers), None)
        if identifier is None:
            raise ValueError(f"Splice annotations lack their peptide index: {path}")
        for row in reader:
            if not (name := row.get(identifier)):
                raise ValueError(f"Missing splice peptide index: {path}")
            if annotations.setdefault(name, row) != row:
                raise ValueError(f"Conflicting annotations for splice peptide index {name!r}")
    return annotations


def _splice_labels(key, fasta):
    if key is not None:
        with Path(key).open(encoding="utf-8") as source:
            content = source.read()
        first = next((line for line in content.splitlines() if line.strip() and not line.startswith("#")), "")
        if first.startswith(">"):
            fasta = key
        elif "\t" in first:
            labels = {}
            for row in csv.reader(content.splitlines(), delimiter="\t"):
                if not row or row[0].startswith("#"):
                    continue
                if len(row) < 2:
                    raise ValueError(f"Invalid tab-separated sequence key in {key}")
                index, value = row[:2]
                if index.casefold() in {"seq_num", "sequence_number", "sequence_id", "id"}:
                    continue
                labels.setdefault(index, []).append(value)
            return labels
        else:
            loaded = safe_load(content)
            if isinstance(loaded, Mapping):
                return loaded
            if isinstance(loaded, list):
                return dict(enumerate(loaded, 1))
            if loaded is not None:
                raise ValueError(f"Invalid sequence-key map: {key}")
    if fasta is not None:
        from pysam import FastxFile

        with FastxFile(str(fasta)) as source:
            labels = {}
            for ordinal, record in enumerate(source, 1):
                selector = int(record.name) if record.name.isdecimal() else ordinal
                label = record.comment if record.name.isdecimal() and record.comment else record.name
                labels[selector] = label
            return labels
    return {}


def _splice_aliases(value, annotations):
    if value is None:
        return
    if isinstance(value, Mapping):
        name = value.get("index", value.get("id"))
        if name is None:
            raise ValueError(f"Missing index in splice alias {value!r}")
        yield str(name), int(value.get("position") or value.get("start") or 1)
        return
    if isinstance(value, (tuple, list)):
        for item in value:
            yield from _splice_aliases(item, annotations)
        return
    for alias in str(value).split(","):
        alias = alias.strip()
        if not alias:
            continue
        if alias in annotations or alias.isdecimal():
            yield alias, 1
            continue
        match = re.fullmatch(r"(.+)[.;](\d+)", alias)
        if match is None:
            yield alias, 1
        else:
            yield match[1], int(match[2])


def write_scored_splice(predictions, variants, key, output, sample, *, flurry_state=None, sample_column=False,
                        fasta=None, release_layout=False):
    """Join saved splice replies, including standalone peptide FASTAs with no annotation TSV."""
    annotations = _splice_annotations(variants)
    labels = _splice_labels(key, fasta)
    predictions = (predictions,) if isinstance(predictions, (str, Path)) else predictions
    method_columns, scores, fasta_labels = {}, {}, {}
    paths = tuple(map(Path, predictions))
    if not release_layout:
        paths = tuple(sorted(paths))
    for method, label_id, allele, sequence, first, values in _reply_rows(
            paths, sample, flurry_state, method_columns, splice=True):
        fallback = () if labels and isinstance(label_id, int) else (label_id,)
        mapped = labels.get(label_id, labels.get(str(label_id), fallback)) or ()
        if not mapped and fallback == () and label_id not in labels and str(label_id) not in labels:
            raise ValueError(f"Predictor sequence identifier {label_id!r} is absent from the splice key")
        for index, offset in _splice_aliases(mapped, annotations):
            if annotations and index not in annotations:
                raise ValueError(f"Unrecognized pVACsplice peptide index {index!r}")
            position = offset if release_layout else offset + max(0, first - 1)
            entry = index, position, allele, sequence
            peptide = scores.setdefault(entry, PeptideReply(sequence, allele))
            fasta_labels.setdefault(entry, label_id)
            if peptide.model_values.setdefault(method, values) != values:
                raise ValueError(f"Conflicting {method} predictions for splice index {index!r}")
    metric_columns = tuple(dict.fromkeys(f"{name} {metric}" for _, columns in sorted(method_columns.items())
                                         for name, metric in columns))
    if release_layout:
        aliases = {**SPLICE_RELEASE_ANNOTATION, **EVIDENCE}
        fields = [*SPLICE_RELEASE_ANNOTATION, "Protein Position", "HLA Allele", "Peptide Length", "Epitope Seq",
                  "Median IC50 Score", "Best IC50 Score", "Best IC50 Score Method", "Median Percentile",
                  "Best Percentile", "Best Percentile Method", *EVIDENCE, "Index", "Fasta Key", *metric_columns]
    else:
        aliases = {**ANNOTATION, **EVIDENCE, "Junction Name": "junction_name", "Anchor": "anchor"} if variants else {}
        fields = [*aliases, "HLA Allele", "Peptide Length", "Sub-peptide Position", "Epitope Seq",
                  "Best IC50 Score Method", "Best IC50 Score", "Best Percentile Method", "Best Percentile",
                  "Median IC50 Score", "Median Percentile", *metric_columns, "Index"]
    if sample_column:
        fields.insert(len(fields) if release_layout else len(fields) - 1, "Sample Name")
    output = Path(output)
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            records = scores.items() if release_layout else sorted(scores.items())
            for (index, position, allele, sequence), peptide in records:
                metadata = annotations.get(index, {})
                scored = peptide.model_values
                best, method, _, middle, _ = _summary(scored, {}, IC50)
                rank, rank_method, _, middle_rank, _ = _summary(scored, {}, PERCENTILE)
                row = {title: metadata.get(title) or metadata.get(alias) or NA for title, alias in aliases.items()}
                row.update({"Index": index, "HLA Allele": allele, "Peptide Length": len(peptide.sequence),
                            "Epitope Seq": peptide.sequence, "Best IC50 Score": best if release_layout else _rounded(best),
                            "Best IC50 Score Method": method, "Best Percentile": rank if release_layout else _rounded(rank),
                            "Best Percentile Method": rank_method,
                            "Median IC50 Score": _rounded(middle), "Median Percentile": _rounded(middle_rank)})
                if release_layout:
                    row["Protein Position"] = position
                    row["Fasta Key"] = fasta_labels[index, position, allele, sequence]
                    for column in ("Gene Expression", "Transcript Expression", "Normal VAF", "Tumor DNA VAF", "Tumor RNA VAF"):
                        if row[column] != NA:
                            row[column] = _rounded(float(row[column]))
                else:
                    row["Sub-peptide Position"] = position
                row.update(dict.fromkeys(metric_columns, NA))
                for values in scored.values():
                    row.update((f"{name} {metric}", value if release_layout else _rounded(value))
                               for (name, metric), value in values.items())
                if sample_column:
                    row["Sample Name"] = sample
                writer.writerow(row)
            stream.close()
            temporary.replace(output)
        finally:
            temporary.unlink(missing_ok=True)


class PredictionReplyParser:
    """Drop-in parser at the workflow boundary where predictor replies already exist."""

    def __init__(self, **request):
        self.request = request

    def execute(self):
        options = self.request
        write_scored_chunk(options["input_iedb_files"], options["input_tsv_file"], options["key_file"],
                           options["output_file"], options["sample_name"], flurry_state=options.get("flurry_state"),
                           sample_column=options.get("add_sample_name_column", False))
