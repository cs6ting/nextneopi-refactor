"""Build the read-only viewer from private, verified project records."""
import argparse
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from nextneopi import workbench
from nextneopi.web_site import RESULTS, canonical, encoded, export_checks, serve, trial_records, validate
from .current import snapshot


def public_library(data, source=None):
    # Only the fields rendered by the method catalogue are copied from the archive.
    source = source or workbench.library()
    methods = {row["task"]: row for row in source["rows"].values()}
    fields = ("id", "repo_ids", "baseline", "alternatives", "benefit", "limitations", "usage", "action")
    rows = {methods[key]["id"]: dict(row, **{field: methods[key][field] for field in fields})
            for key, row in data["rows"].items()}
    return dict(data, rows=rows, observed=data["date"], repositories=source["repositories"])


def bundle():
    data = snapshot()
    source = workbench.library()
    result = {"format": 1, "current": data, "library": public_library(data, source),
              "trials": trial_records(source)}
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
        serve(payload, port=args.port)
        return
    with NamedTemporaryFile(dir=args.export.parent, delete=False) as out:
        out.write(encoded(payload))
    Path(out.name).replace(args.export)


if __name__ == "__main__":
    main()
