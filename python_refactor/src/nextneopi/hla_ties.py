"""Candidate keys and allele membership for the native HLA tie reports."""

from hashlib import sha256
import json

from .candidate_filter import LOCUS


PVAC_FIELDS = (*LOCUS, "Index", "Transcript", "Peptide Length", "Sub-peptide Position",
               "MT Epitope Seq", "WT Epitope Seq", "HLA Allele")
MIX_FIELDS = ("Chromosome", "Positions", "Ref", "Alt", "Symbol", "Transcript", "Variant_Type", "Variant",
              "Peptide", "Context")


def candidate_key(row, fields):
    """Key by published biological fields, never by score, chosen model or row offset."""
    # Pandas re-exports missing WT peptides as '-' in the CCF/reference tables.
    return tuple("NA" if k == "WT Epitope Seq" and row.get(k) in ("", "-") else row.get(k, "")
                 for k in fields)


def group(order, candidates):
    names = list(dict.fromkeys(order))
    if len(names) < 2:
        raise ValueError("A tied HLA group requires distinct alleles")
    return {"representative": names[0], "ordered_alleles": names, "alleles": sorted(names),
            "candidates": candidates}


def pvac_group(rows):
    # One mutation can tie across several peptides/transcripts and repeat a model.
    unique = {candidate_key(row, PVAC_FIELDS) for row in rows}
    candidates = [dict(zip(PVAC_FIELDS, key, strict=True)) for key in sorted(unique)]
    return group((row["HLA Allele"] for row in rows), candidates)


def add_mix_group(groups, row, fields, models, query, retained):
    key = candidate_key(row, fields)
    identifier = sha256(json.dumps(key, separators=(",", ":")).encode()).hexdigest()
    candidate = dict(zip(fields, key, strict=True))
    item = group(models, [candidate])
    if item["representative"] != row["BestAllele"] or len(models) != len(item["alleles"]):
        raise ValueError("MixMHC2pred tie does not match the scored winner or has duplicate models")
    item["filtered"] = retained
    if identifier in groups:
        existing = groups[identifier]
        if any(existing[k] != v for k, v in item.items()):
            raise ValueError("Conflicting ties for a MixMHC2pred candidate")
        existing["queries"] = sorted(set(existing["queries"]) | {query})
    else:
        groups[identifier] = dict(item, queries=[query])


def tie_report(fields, groups):
    return {"schema": "hla-ties-v1", "candidate_fields": fields, "group_count": len(groups), "groups": groups}


def tie_index(report):
    """Join either full or filtered tables to the same group, independent of input order."""
    fields, groups = report["candidate_fields"], report["groups"]
    if report["schema"] != "hla-ties-v1" or report["group_count"] != len(groups) or not fields:
        raise ValueError("Inconsistent HLA tie report")
    index = {}
    for identifier, item in groups.items():
        order = item["ordered_alleles"]
        if (not item["candidates"] or len(set(order)) < 2 or sorted(set(order)) != item["alleles"]
                or order[0] != item["representative"]):
            raise ValueError("Inconsistent HLA tie group")
        for row in item["candidates"]:
            key = candidate_key(row, fields)
            if key in index or row.keys() != set(fields):
                raise ValueError("Ambiguous HLA candidate key")
            index[key] = identifier
    return index
