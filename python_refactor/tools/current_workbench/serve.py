"""Build the read-only viewer from private, verified project records."""
import argparse
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from nextneopi import workbench
from nextneopi.web_site import RESULTS, canonical, encoded, export_checks, serve, trial_records, validate
from .current import VALIDATION, read, require, snapshot


def public_library(data, source=None):
    # Only the fields rendered by the method catalogue are copied from the archive.
    source = source or workbench.library()
    methods = {row["task"]: row for row in source["rows"].values()}
    fields = ("id", "repo_ids", "baseline", "alternatives", "benefit", "limitations", "usage", "action")
    rows = {methods[key]["id"]: dict(row, **{field: methods[key][field] for field in fields})
            for key, row in data["rows"].items()}
    return dict(data, rows=rows, observed=data["date"], repositories=source["repositories"])


def history(data, source):
    """Keep end-to-end clocks separate from same-input module measurements."""
    rows = data["rows"]
    archive = {r["task"]: r["comparison"] for r in source["rows"].values()}
    require(archive.keys() == rows.keys(), "Historical tasks differ")
    for task, item in rows.items():
        require(all(archive[task].get(k) == v for k, v in item["comparison"].items()),
                "Historical verdict differs")
    timing = read(VALIDATION / "20261223-timing/server_receipt.json")
    trace = read(VALIDATION / "20261223-arriba/history.json")
    baseline = read(VALIDATION / "20261223-arriba/verify-history.json")
    old = trace[baseline["source"][:8]]
    full = trace[source["version"]]
    require(baseline["identity_verified"] and old["source"] == baseline["source"]
            and full["record"] == timing["new_run_sha256"] and full["manifest"] == old["manifest"]
            and abs(full["elapsed"] - archive["arriba_native_evidence"]["timing"]["full"]) < .001,
            "Arriba run identity differs")
    require(timing["failures"] and "原程序复算" in archive["immunogenicity"]["scope"],
            "Review the original IGS status before publishing")
    units = []
    seen = set()
    for key, comparison in source["timing_units"].items():
        members = comparison["tasks"]
        require(set(members) <= rows.keys() and not seen.intersection(members), "Overlapping timing units")
        seen.update(members)
        unit = {k: comparison[k] for k in ("teacher", "full", "jobs", "tasks", "scope", "combined",
                                            "retest_date", "latest", "verdict", "stale", "long")}
        unit["key"] = key
        unit["label"] = comparison.get("label") or rows[members[0]]["label"]
        unit["ratio"] = (None if unit["stale"] or comparison["verdict"] == "仅空例"
                         else comparison["teacher"] / comparison["latest"])
        units.append(unit)
    require(sum(u["jobs"] for u in units) == timing["successful"], "Incomplete teacher job mapping")
    return dict(wall=source["wall"], version=source["version"], date=source["observed"][:10],
                units=units, missing=sorted(rows.keys() - seen), original_igs_failed=True,
                versions={k: v["version"] for k, v in archive.items()},
                clones={k: v["clones"] for k, v in archive.items() if v["clones"]},
                arrivals=[dict(version=r["source"][:8], seconds=r["elapsed"]) for r in (old, full)])



def bundle():
    data = snapshot()
    source = workbench.library()
    result = {"format": 1, "current": data, "library": public_library(data, source),
              "trials": trial_records(source)}
    result["library"]["history"] = history(data, source)
    result["review_source"] = source["source"]
    validate(result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--export", type=Path, help="Private JSON for a separate read-only server")
    parser.add_argument("--project", default="nextNEOpi", help="Display name stored only in the private export")
    args = parser.parse_args()
    os.umask(0o077)
    payload = bundle()
    payload["library"]["project"] = args.project
    if not args.export:
        from .desk import Portal, configure
        serve(payload, port=args.port, handler=Portal,
              setup=lambda server: configure(server, Path("results/.preview")))
        return
    with NamedTemporaryFile(dir=args.export.parent, delete=False) as out:
        out.write(encoded(payload))
    Path(out.name).replace(args.export)


if __name__ == "__main__":
    main()
