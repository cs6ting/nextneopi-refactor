"""Compare normalized calls to explicitly supplied labels on a common evaluation set."""

import json
from hashlib import sha256
from math import fsum


def fingerprint(payload: dict) -> str:
    encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return sha256(encoded.encode()).hexdigest()


def _ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def _detected(value):
    # Counts only evaluable entries. False is an explicit negative, 0 is a measurement.
    return value is not False and value is not None


def _matches(left, right):
    return _detected(left) == _detected(right) and left == right


def revision_changes(prior: dict, current: dict, revision: int) -> dict:
    """Record changed calls even if all methods agreed in both rounds."""
    old = {row["key"]: row for row in prior["rows"]}
    changes = {
        "from_revision": revision, "previous_sha256": prior.get("evidence_sha256"),
        "added": 0, "changed": 0, "updated": 0, "reference_resolved": 0, "reference_added": 0,
    }
    for row in current["rows"]:
        previous = old.get(row["key"])
        reference = row.get("reference_status")
        if reference == "different" and (not previous or previous.get("reference_status") != "different"):
            changes["reference_added"] += 1
        if previous is None:
            changes["added"] += 1
            continue
        if previous.get("reference_status") == "different" and reference == "match":
            changes["reference_resolved"] += 1
        if previous["status"] != row["status"]:
            changes["changed"] += 1
        before = {key: value for key, value in previous["values"].items()
                  if not _matches(value, row["values"][key])}
        if before:
            row["previous_values"] = before
            changes["updated"] += 1
    return changes


def benchmark(plan: dict, rows: list[dict], reference: dict) -> dict:
    """Attach per-event annotations and compare methods on identical denominators.

    This is a caller-provided reference, not an assertion of independent ground truth.
    Missing observations must not inflate false positives or false negatives.
    """
    methods = [item["id"] for item in plan["methods"]]
    known, common = [], []
    for row in rows:
        expected = reference["calls"].get(row["key"])
        row["expected"] = expected
        if expected is None:
            row["reference_status"] = "unlabeled"
            continue
        known.append(row)
        values = list(row["values"].values())
        if None not in values:
            common.append(row)
        if any(v is not None and not _matches(v, expected) for v in values):
            row["reference_status"] = "different"
        elif None in values:
            row["reference_status"] = "incomplete"
        else:
            row["reference_status"] = "match"

    positives = [row for row in common if _detected(row["expected"])]
    measured = [row for row in positives if all(_detected(v) for v in row["values"].values())]
    scores = {}
    for method in methods:
        stats = {"available": sum(row["values"][method] is not None for row in known)}
        scores[method] = stats
        if plan["numeric"]:
            errors = [abs(row["values"][method] - row["expected"]) for row in measured]
            stats["mae"] = _ratio(fsum(errors), len(errors))
            continue
        tp = sum(_detected(row["values"][method]) for row in positives)
        fp = sum(_detected(row["values"][method]) for row in common if row["expected"] is False)
        fn = len(positives) - tp
        matched = sum(_matches(row["values"][method], row["expected"]) for row in positives)
        stats.update({
            "tp": tp, "fp": fp, "fn": fn, "tn": len(common) - tp - fp - fn,
            "precision": _ratio(tp, tp + fp), "recall": _ratio(tp, tp + fn),
            "f1": _ratio(2 * tp, 2 * tp + fp + fn),
            "exact_positive_rate": _ratio(matched, len(positives)),
            "unique_confirmed": sum(row["status"] == "single" and _matches(row["values"][method], row["expected"])
                                    for row in positives),
        })

    return {
        "source": reference["source"], "version": reference["version"],
        "sha256": fingerprint(reference), "labeled": len(known), "common": len(common),
        "positives": len(positives), "measured": len(measured), "scores": scores,
        "different": sum(row["reference_status"] == "different" for row in known),
        "shared_mismatch": sum(row["status"] in ("shared", "negative") and row["reference_status"] == "different"
                               for row in common),
    }
