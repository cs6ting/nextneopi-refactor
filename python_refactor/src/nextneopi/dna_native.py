"""Lazy Linux builds for optional DNA kernels, outside the installed package."""

import ctypes
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import os
from pathlib import Path
import platform
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory


SYMBOLS = {"markdup": ("queryname_mask",), "ubam": ("paired_ubam",), "realign_gather": ("gather",),
           "realign_scores": ("scores", "best", "accumulate")}


def _build_inputs(name):
    source = Path(__file__).with_name(name + ".cpp")
    args = ["-std=c++17", "-O3", "-fPIC", "-shared"]
    identity = [platform.machine(), sys.version, sysconfig.get_config_var("SOABI")]
    if name == "realign_scores":
        args += ["-I" + sysconfig.get_path("include"), str(source)]
    else:
        import pysam

        library = Path(pysam.libchtslib.__file__).resolve()
        identity += [pysam.__version__, library.stat().st_size, library.stat().st_mtime_ns]
        args += ["-I" + inc for inc in pysam.get_include()]
        args += [str(source), str(library)]
        if name == "ubam":
            args.append("-lz")
    key = sha256(source.read_bytes() + repr((args, identity)).encode()).hexdigest()
    return args, key


def _build(name):
    import fcntl

    args, key = _build_inputs(name)
    cache = os.environ.get("NEXTNEOPI_DNA_CACHE")
    if not cache:
        cache = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "nextneopi" / "dna"
    folder = Path(cache) / key
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    info = folder.stat()
    if folder.is_symlink() or info.st_uid != os.geteuid() or info.st_mode & 0o077:
        raise PermissionError("DNA build cache must be private")
    target = folder / ("_" + name + ".so")
    # All shard workers use the same cache key. A killed compiler must not
    # expose an incomplete module, and only one worker builds each artifact.
    with (folder / "build.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not target.exists():
            with TemporaryDirectory(dir=folder) as temporary:
                staged = Path(temporary) / target.name
                subprocess.run([os.environ.get("CXX") or "c++", *args, "-o", str(staged)],
                               check=True, timeout=60, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                staged.replace(target)
    return target


@lru_cache(maxsize=None)
def _load(name):
    if not sys.platform.startswith("linux") or sys.byteorder != "little" or sys.maxsize <= 2**32:
        return None, "requires 64-bit little-endian Linux"
    try:
        path = _build(name)
        if name == "realign_scores":
            spec = spec_from_file_location(f"{__package__}._realign_scores", path)
            if spec is None or spec.loader is None:
                return None, "no extension loader"
            library = module_from_spec(spec)
            spec.loader.exec_module(library)
        else:
            library = ctypes.CDLL(str(path))
        for symbol in SYMBOLS[name]:
            getattr(library, symbol)
        return library, str(path)
    except subprocess.CalledProcessError as exc:
        return None, (exc.stderr or b"").decode(errors="replace")[-1200:]
    except (OSError, ImportError, AttributeError, RuntimeError, subprocess.SubprocessError) as exc:
        return None, str(exc)


def library(name):
    """Unavailable toolchains use the original implementation, input errors propagate."""
    return _load(name)[0]


def native_scores():
    if os.environ.get("NEXTNEOPI_REALIGN_SCORES", "native") == "native":
        return library("realign_scores")
    return None
