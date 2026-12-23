"""Re-merge checked pVACseq shards without running predictors or changing checkpoints.

By default use the independent, sorted order. Historical reproduction additionally
requires the original concat task directories (log and staged symlink names only).
"""
import argparse
import ast
from hashlib import sha256
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .hla_order import order_record, replay_order
from .prediction_workflow import SUMMARY, merge_alleles, table_paths
from .task_graph import file_stamp, write_status


def _logged_names(directory: Path, text: str, sample: str, kind: str) -> list[str]:
    marker = "pVACseq_" + ("all" if kind == "all_epitopes" else kind) + "_files"
    lines = [line for line in text.splitlines() if line.startswith("[") and marker in line]
    if len(lines) != 1:
        raise ValueError(f"Missing or ambiguous concat log for {kind}")
    links = ast.literal_eval(lines[0])
    if not isinstance(links, list) or not links:
        raise ValueError("Expected a nonempty concat input list")
    names = []
    for entry in links:
        if not isinstance(entry, str) or not re.fullmatch(r"(?:\./)?[0-9]*" + marker, entry):
            raise ValueError("Unexpected staged input name")
        link = directory / entry
        if not link.is_symlink():
            raise ValueError("Missing concat input link")
        # Never open or follow the original prediction outputs.
        target = link.readlink().name
        if not target.startswith(sample + "_") or not target.endswith("." + kind + ".tsv"):
            raise ValueError("Wrong sample or table type in concat task")
        names.append(target.removeprefix(sample + "_").removesuffix("." + kind + ".tsv"))
    return names


def historical_order(directories, case, sample, classes, alleles):
    names, logs, seen = [], [], set()
    for directory in directories:
        log = (directory / ".command.out").read_bytes()
        all_names = _logged_names(directory, log.decode(), sample, "all_epitopes")
        if all_names != _logged_names(directory, log.decode(), sample, "filtered"):
            raise ValueError("Filtered and full inputs have different orders")
        matches = [mhc for mhc, members in classes.items() if sorted(members) == sorted(all_names)]
        if len(matches) != 1 or matches[0] in seen:
            raise ValueError("Unexpected or repeated HLA class in concat inputs")
        seen.add(matches[0])
        names.extend(all_names)
        logs.append({"class": matches[0], "links": len(all_names), "sha256": sha256(log).hexdigest()})
    if seen != set(classes):
        raise ValueError("Incomplete concat history")
    record = order_record(names, case, "pvacseq")
    replay_order(alleles, record, case, "pvacseq")
    return record, logs


def remerge(work: Path, destination: Path, case: str, *, concat_dirs=(), tumor_sample=None):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", case):
        raise ValueError("Invalid case")
    sample = tumor_sample or case + "_tumor"
    if Path(sample).name != sample or sample in {".", ".."}:
        raise ValueError("Invalid sample")
    work = work.resolve(strict=True)
    if destination.is_symlink() or destination.exists() or destination.resolve().is_relative_to(work):
        raise ValueError("Choose a new destination outside prediction-work")
    manifest = work / "prediction-execution.json"
    raw = manifest.read_bytes()
    state = json.loads(raw)
    identity = state["identity"]
    if state["state"] != "SUCCEEDED" or identity["case"] != case:
        raise ValueError("Expected a successful prediction for the requested case")
    if identity.get("tumor_sample_name", case + "_tumor") != sample:
        raise ValueError("Prediction sample mismatch")
    alleles = identity["alleles"]
    if not alleles or alleles != sorted(set(alleles)):
        raise ValueError("Invalid prediction allele list")
    tables, receipts, classes, stamps = {}, {}, {}, {}
    for i, name in enumerate(alleles, 1):
        key = f"allele-{i:03}"
        shard = work / key
        receipts[name] = shard / "outputs.json"
        tables[name] = table_paths(shard, sample, per_allele=True)
        expected = [receipts[name], *(p for group in tables[name].values() for p in group.values())]
        checkpoint = state["checkpoints"][key]
        if list(map(Path, checkpoint["outputs"])) != expected:
            raise ValueError("Wrong shard paths or sample")
        for path, stamp in zip(expected, checkpoint["fingerprints"], strict=True):
            if file_stamp(path) != stamp:
                raise ValueError("Prediction shard changed")
            stamps[path] = stamp
        result = json.loads(receipts[name].read_bytes())
        if result["exit_code"] or not result["classes"] or set(result["classes"]) - tables[name].keys():
            raise ValueError("Invalid or incomplete prediction shard")
        for mhc in result["classes"]:
            classes.setdefault(mhc, []).append(name)
    order, logs = (historical_order(concat_dirs, case, sample, classes, alleles)
                   if concat_dirs else (None, []))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "result"
        merged = table_paths(stage, case)
        for mhc in merged:
            (stage / mhc).mkdir(parents=True)
        merge_alleles(case, tables, receipts, merged, stage / SUMMARY, order=order)
        if manifest.read_bytes() != raw or any(file_stamp(p) != s for p, s in stamps.items()):
            raise ValueError("Prediction inputs changed during merge")
        provenance = {"mode": "history" if logs else "independent", "concat_logs": logs,
                      "manifest_sha256": sha256(raw).hexdigest(), "checked_files": len(stamps)}
        write_status(stage / "remerge.json", provenance)
        if order is not None:
            write_status(stage / "options.json", {"hla_input_orders": {case: {"pvacseq": order}}})
        stage.rename(destination)
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--destination", required=True, type=Path)
    parser.add_argument("--tumor-sample")
    parser.add_argument("--concat-dir", type=Path, action="append", default=[],
                        help="Historical reproduction only. Supply one directory per emitted class.")
    args = parser.parse_args()
    print(json.dumps(remerge(args.work, args.destination, args.case,
                             concat_dirs=args.concat_dir, tumor_sample=args.tumor_sample)))


if __name__ == "__main__":
    main()
