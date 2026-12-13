"""Read OptiType 1.3.5 reference files as data for the native HLA workflow."""

import ast
import csv
from pathlib import Path
import re
from shutil import which
import sys


_TABLE_SUFFIXES = {".h5", ".hdf5"}
_INDEX_SUFFIXES = ("txt.concat", "txt.limits", "rid.concat", "rid.limits")
_FOUR_DIGIT = re.compile(r"[A-Z0-9]+\*\d+:\d+[A-Z]?")


def text(value):
    return (value.decode("utf-8") if isinstance(value, bytes) else str(value)).strip()


def reference_id(value):
    return "_".join(part.removeprefix("HLA:") for part in text(value).split("_"))


def reference_rows(path: Path, key: str, columns: set[str]):
    if path.suffix.lower() in _TABLE_SUFFIXES:
        import pandas as pd

        try:
            table = pd.read_hdf(path, key=key)
        except KeyError as error:
            raise ValueError(f"OptiType reference {path} lacks HDF5 dataset /{key}") from error
        except ImportError as error:
            raise RuntimeError(f"Reading OptiType HDF5 reference {path} requires PyTables") from error
        if key == "table" and "id" not in table.columns and not isinstance(table.index, pd.RangeIndex):
            table = table.assign(id=table.index)
        fields, rows = set(table.columns), table.to_dict("records")
    else:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fields, rows = set(reader.fieldnames or ()), list(reader)
    if missing := columns - fields:
        raise ValueError(f"OptiType reference {path} ({key}) lacks columns: {', '.join(sorted(missing))}")
    return rows


def _source_allowlist(path: Path):
    # The release places this reference list next to the pipeline code. Read
    # the literal assignment without importing or running that code.
    source = ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
    for node in source.body:
        if not isinstance(node, ast.Assign) or not any(isinstance(target, ast.Name) and target.id == "freq_alleles"
                                                      for target in node.targets):
            continue
        value = node.value
        if isinstance(value, ast.Call) and isinstance(value.func, ast.Attribute) and value.func.attr == "split":
            value = value.func.value
        return ast.literal_eval(value)
    raise ValueError(f"OptiType 1.3.5 frequency list is absent from {path}")


def frequent_alleles(path: Path) -> set[str]:
    if path.suffix.lower() == ".py":
        records = _source_allowlist(path)
        words = records.split() if isinstance(records, str) else records
    else:
        words = (word for line in path.read_text(encoding="utf-8-sig").splitlines()
                 for word in line.split("#", 1)[0].split())
    alleles = {text(word).removeprefix("HLA-") for word in words}
    if not alleles or any(_FOUR_DIGIT.fullmatch(allele) is None for allele in alleles):
        raise ValueError(f"Invalid OptiType four-digit allele list in {path}")
    return alleles


def packed_panel_files(prefix: Path) -> tuple[Path, ...]:
    return tuple(Path(f"{prefix}.{suffix}") for suffix in _INDEX_SUFFIXES)


def _first_file(candidates) -> Path | None:
    return next((path for path in candidates if path.is_file()), None)


def discover_optitype_assets(bundle: Path, paths: dict[str, Path]) -> dict[str, Path]:
    """Resolve a release checkout, installed data directory or explicit inputs."""
    explicit = paths.get("optitype_reference")
    if explicit is not None:
        roots = [explicit]
    else:
        roots = [paths[key].parent for key in ("optitype_metadata", "hla_dna", "hla_rna") if key in paths]
        roots.extend(bundle / area / name for area in ("references", "databases")
                     for name in ("OptiType", "optitype"))
        package_share = Path(sys.prefix) / "share"
        roots.extend(sorted(package_share.glob("optitype*")))
        if executable := which("OptiTypePipeline.py"):
            roots.append(Path(executable).resolve().parent)
    data = tuple(dict.fromkeys(directory for root in roots for directory in (root / "data", root)))
    assets = {}
    metadata = paths.get("optitype_metadata") or _first_file(directory / "alleles.h5" for directory in data)
    if metadata is not None:
        assets["optitype_metadata"] = metadata
        if metadata.name == "alleles.h5" and "optitype_features" not in paths:
            assets["optitype_features"] = metadata
    if "optitype_frequency" not in paths:
        # Keep the population list adjacent to the selected allele table when
        # multiple installations are available.
        folders = (*((metadata.parent, metadata.parent.parent) if metadata is not None else ()), *data)
        frequency = _first_file(folder / name for folder in dict.fromkeys(folders)
                                for name in ("frequent_alleles.txt", "OptiTypePipeline.py"))
        if frequency is not None:
            assets["optitype_frequency"] = frequency
    for kind in ("dna", "rna"):
        prefix, fasta = f"hla_{kind}", f"hla_{kind}_fasta"
        if fasta in paths:
            continue
        if prefix in paths and all(file.is_file() for file in packed_panel_files(paths[prefix])):
            continue
        panel = _first_file(directory / f"hla_reference_{kind}{suffix}" for directory in data
                            for suffix in (".fasta", ".fasta.gz"))
        if panel is not None:
            assets[fasta] = panel
    return assets


def optitype_inputs(paths: dict[str, Path], *, rna: bool) -> tuple[Path, Path, Path | None, Path | None]:
    """Validate configured inputs and identify the native panel reader."""
    prefix_key = "hla_rna" if rna else "hla_dna"
    metadata, frequency, features = (paths.get(key) for key in
                                     ("optitype_metadata", "optitype_frequency", "optitype_features"))
    fasta = paths.get(f"{prefix_key}_fasta")
    prefix = paths.get(prefix_key)
    missing = [f"paths.{key}" for key, path in (("optitype_metadata", metadata), ("optitype_frequency", frequency))
               if path is None or not path.is_file()]
    if features is not None and not features.is_file():
        missing.append("paths.optitype_features")
    if fasta is not None:
        if not fasta.is_file():
            missing.append(f"paths.{prefix_key}_fasta")
    elif prefix is None or not all(file.is_file() for file in packed_panel_files(prefix)):
        missing.append(f"paths.{prefix_key}_fasta or the four packed files at paths.{prefix_key}")
    if missing:
        raise ValueError(f"Missing OptiType reference data: {', '.join(missing)}. "
                         "Supply paths.optitype_reference with the local OptiType 1.3.5 release directory.")
    return metadata, frequency, fasta, prefix
