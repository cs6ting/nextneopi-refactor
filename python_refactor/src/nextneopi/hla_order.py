"""Record and replay HLA input permutations without importing calls or scores."""

from collections import defaultdict, deque
from hashlib import sha256
import json


def _fingerprint(names):
    return sha256(json.dumps(names, separators=(",", ":")).encode()).hexdigest()


def order_record(names: list[str], case: str, branch: str) -> dict:
    """Encode positions relative to the sorted multiset, retaining duplicate models."""
    ordered = sorted(names)
    positions = defaultdict(deque)
    for i, name in enumerate(ordered):
        positions[name].append(i)
    return {"case": case, "branch": branch, "sha256": _fingerprint(ordered), "positions": [positions[name].popleft() for name in names]}


def replay_order(names: list[str], record: dict, case: str, branch: str) -> list[str]:
    """Accept only a complete permutation of the current run's inputs."""
    if not isinstance(record, dict) or record.keys() != {"case", "branch", "sha256", "positions"}:
        raise ValueError("Expected HLA input sha256 and positions")
    if record["case"] != case or record["branch"] != branch:
        raise ValueError("HLA order belongs to another case or prediction branch")
    positions = record["positions"]
    ordered = sorted(names)
    if (not isinstance(positions, list) or any(type(i) is not int for i in positions)
            or sorted(positions) != list(range(len(names))) or record["sha256"] != _fingerprint(ordered)):
        raise ValueError("HLA input order does not match current allele multiset")
    return [ordered[i] for i in positions]


def configured_order(options: dict, case: str, branch: str) -> dict | None:
    """Cases without an explicit record keep their own deterministic input order."""
    records = options.get("hla_input_orders", {})
    if not isinstance(records, dict):
        raise ValueError("hla_input_orders must be keyed by case")
    entry = records.get(case, {})
    if not isinstance(entry, dict) or entry.keys() - {"pvacseq", "mixmhc"}:
        raise ValueError("Expected pvacseq or mixmhc order records by case")
    if branch in entry and not isinstance(entry[branch], dict):
        raise ValueError("Expected an HLA input order record")
    return entry.get(branch)
