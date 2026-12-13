"""Content identity for the nextNEOpi package loaded by a workflow."""

from hashlib import sha256
import json
from pathlib import Path
import sys


def source_manifest(package: Path) -> dict[str, str]:
    return {
        path.relative_to(package).as_posix(): sha256(path.read_bytes()).hexdigest()
        for path in sorted(package.rglob("*"))
        if path.is_file() and "__pycache__" not in path.relative_to(package).parts
        and path.suffix not in {".pyc", ".pyo"} and path.name != ".DS_Store"
    }


def source_digest(manifest: dict[str, str]) -> str:
    canonical = json.dumps(manifest, sort_keys=True, separators=(",", ":"))
    return sha256(canonical.encode()).hexdigest()


def require_source(expected: str, actual: str) -> None:
    if expected != actual:
        raise ValueError(f"nextNEOpi source mismatch: expected {expected}, loaded {actual}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python -m nextneopi.source_provenance PACKAGE_DIRECTORY")
    print(source_digest(source_manifest(Path(sys.argv[1]))))
