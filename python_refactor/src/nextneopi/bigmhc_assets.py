"""Locate the licensed BigMHC_IM 1.0 resources without importing its runtime."""

from pathlib import Path
import re


_MODEL_TAGS = (512, 1024, 2048, 4096, 8192, 16384, 32768)
_IM_FIELDS = {"condenser.att.weight", "condenser.att.bias", "condenser.out.weight", "condenser.out.bias"}


def member_roots(root: Path) -> tuple[Path, ...]:
    return tuple(root / "models" / f"bat{tag}" for tag in _MODEL_TAGS)


def _layers(directory: Path) -> dict[str, Path]:
    entries = {}
    for path in directory.glob("*.lyr"):
        match = re.fullmatch(r"\d+_(.+)\.lyr", path.name)
        if match is None or match[1] in entries or not path.is_file():
            raise ValueError(f"Invalid BigMHC_IM checkpoint entry in {directory}")
        entries[match[1]] = path
    return entries


def member_files(member: Path) -> tuple[dict[str, Path], dict[str, Path]]:
    base, im = _layers(member), _layers(member / "im")
    if len(base) != 36 or im.keys() != _IM_FIELDS or not im.keys() <= base.keys():
        raise ValueError(f"Unexpected BigMHC_IM 1.0 checkpoint layout in {member}")
    return base, im


def asset_files(root: Path) -> tuple[Path, ...]:
    root = root.resolve()
    pseudo = root / "data/pseudoseqs.csv"
    if not pseudo.is_file():
        raise FileNotFoundError(pseudo)
    files = [pseudo]
    for member in member_roots(root):
        base, im = member_files(member)
        files.extend(sorted(base.values()))
        files.extend(sorted(im.values()))
    return tuple(files)
