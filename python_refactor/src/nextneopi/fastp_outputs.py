"""Route fastp-compatible FASTQ streams and publish their numbered partitions."""

from argparse import ArgumentParser
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass
from gzip import open as gzip_open
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory


@dataclass(frozen=True, slots=True)
class FastpOutputs:
    merged: Path | None = None
    include_unmerged: bool = False
    unpaired1: Path | None = None
    unpaired2: Path | None = None
    failed: Path | None = None
    split_count: int = 0
    split_lines: int = 0
    split_digits: int = 4
    split_directory: Path | None = None
    unmerged: tuple[Path, ...] = ()

    @property
    def splitting(self):
        return bool(self.split_count or self.split_lines)

    @property
    def fixed(self):
        return tuple(dict.fromkeys(path for path in (self.merged, self.unpaired1, self.unpaired2, self.failed,
                                                    *self.unmerged) if path))

    @property
    def active(self):
        return bool(self.fixed or self.splitting)


def fastp_output_settings(flags, *, paired: bool, work: Path, downstream=()):
    parser = ArgumentParser(add_help=False, allow_abbrev=False, exit_on_error=False)
    parser.add_argument("-m", "--merge", action="store_true")
    parser.add_argument("--merged_out", type=Path)
    parser.add_argument("--include_unmerged", action="store_true")
    parser.add_argument("--unpaired1", type=Path)
    parser.add_argument("--unpaired2", type=Path)
    parser.add_argument("--failed_out", type=Path)
    split = parser.add_mutually_exclusive_group()
    split.add_argument("-s", "--split", dest="split_count", type=int, default=0)
    split.add_argument("-S", "--split_by_lines", dest="split_lines", type=int, default=0)
    parser.add_argument("-d", "--split_prefix_digits", dest="split_digits", type=int, default=4)
    args, remaining = parser.parse_known_args(flags)
    if not paired and (args.merge or args.unpaired1 or args.unpaired2):
        raise ValueError("fastp merging and singleton outputs require paired FASTQ input")
    if (args.merged_out or args.include_unmerged) and not args.merge:
        raise ValueError("fastp --merged_out and --include_unmerged require --merge")
    if args.split_count not in range(1000) or args.split_count == 1 or args.split_lines < 0 or args.split_lines % 4:
        raise ValueError("fastp split needs 2–999 files or a positive multiple of four FASTQ lines")
    if not 0 <= args.split_digits <= 10:
        raise ValueError("fastp split prefix width must be between zero and ten")

    def path(value):
        return (work / value).resolve() if value is not None else None

    outputs = FastpOutputs(
        merged=path(args.merged_out or Path("merged.fastq.gz")) if args.merge else None,
        include_unmerged=args.include_unmerged, unpaired1=path(args.unpaired1),
        unpaired2=path(args.unpaired2 or args.unpaired1), failed=path(args.failed_out),
        split_count=args.split_count, split_lines=args.split_lines, split_digits=args.split_digits,
        split_directory=(work / "split").resolve() if args.split_count or args.split_lines else None,
        unmerged=tuple(path(Path("unmerged") / item.name) for item in downstream) if args.merge else (),
    )
    singletons = set(filter(None, (outputs.unpaired1, outputs.unpaired2)))
    names = [item for item in (outputs.merged, outputs.failed, *sorted(singletons), *outputs.unmerged) if item]
    if len(names) != len(set(names)) or set(names) & {item.resolve() for item in downstream}:
        raise ValueError("fastp merged, failed, unmerged and singleton outputs must use separate files")
    if outputs.split_directory is not None:
        if any(item.is_relative_to(outputs.split_directory) for item in names):
            raise ValueError("Auxiliary fastp outputs must be separate from the generated split directory")
        basenames = [item.name for item in (*downstream, *((outputs.merged,) if outputs.merged else ()))]
        if len(basenames) != len(set(basenames)):
            raise ValueError("Split FASTQ output names must be unique")
    return outputs, remaining


@dataclass(frozen=True, slots=True)
class FastqRoute:
    paired: tuple[bytes, ...] = ()
    merged: bytes | None = None
    singleton: tuple[int, bytes] | None = None
    failed: tuple[bytes, ...] = ()


@contextmanager
def atomic_fastq(path: Path, compression: int):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(prefix=f".{path.name}-", dir=path.parent, delete=False) as temporary:
        staged = Path(temporary.name)
    try:
        if path.suffix == ".gz":
            with gzip_open(staged, "wb", compresslevel=compression) as handle:
                yield handle
        else:
            with staged.open("wb") as handle:
                yield handle
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)


def _split_sizes(records, options):
    if options.split_count:
        size, leftover = divmod(records, options.split_count)
        yield from (size + (index < leftover) for index in range(options.split_count))
    else:
        size = options.split_lines // 4
        whole, tail = divmod(records, size)
        yield from (size for _ in range(whole))
        if tail or not whole:
            yield tail


def _split_fastq(source, filename, records, options, compression):
    paths = []
    with source.open("rb") as stream:
        for index, size in enumerate(_split_sizes(records, options), 1):
            prefix = str(index).zfill(options.split_digits)
            path = options.split_directory / f"{prefix}.{filename.name}"
            with atomic_fastq(path, compression) as target:
                for _ in range(size):
                    lines = [stream.readline() for _ in range(4)]
                    if not all(lines):
                        raise ValueError(f"Truncated FASTQ spool for {filename}")
                    target.writelines(lines)
            paths.append(path)
        if stream.read(1):
            raise ValueError(f"Unexpected extra reads in FASTQ spool for {filename}")
    return paths


@contextmanager
def route_fastq_outputs(primary, options, compression, *, keep_paired):
    """Preserve mate order for alignment while exporting independent fastp streams."""
    streams = (*primary, *((options.merged,) if options.merged else ()))
    if options.splitting and len({path.name for path in streams}) != len(streams):
        raise ValueError("fastp split streams must have distinct FASTQ filenames")
    if len(options.unmerged) not in {0, len(primary)}:
        raise ValueError("fastp unmerged output paths must match the primary FASTQ layout")
    if set(options.fixed) & {path.resolve() for path in primary}:
        raise ValueError("fastp auxiliary outputs must be separate from the primary FASTQs")
    with ExitStack() as stack:
        temporary = Path(stack.enter_context(TemporaryDirectory(prefix="nextneopi-fastp-")))
        targets = {path: stack.enter_context(atomic_fastq(path, compression))
                   for path in dict.fromkeys((*primary, *options.fixed))}
        split_targets = ()
        # The regular fastp stream contains paired/unmerged reads. The
        # combined stream has different cardinality and is split separately.
        counts = [0] * len(streams)
        if options.splitting:
            sources = [temporary / f"{index}.fastq" for index in range(len(streams))]
            split_targets = tuple(stack.enter_context(path.open("wb")) for path in sources)
        products = list(options.fixed)

        def regular(route):
            for index, (path, record) in enumerate(zip(primary, route.paired, strict=bool(route.paired))):
                if keep_paired or route.merged is None:
                    targets[path].write(record)
                if options.unmerged and route.merged is None:
                    targets[options.unmerged[index]].write(record)
                if options.splitting and route.merged is None:
                    split_targets[index].write(record)
                    counts[index] += 1

        def write(route):
            regular(route)
            if route.singleton is not None:
                side, record = route.singleton
                path = (options.unpaired1, options.unpaired2)[side]
                if path is not None:
                    targets[path].write(record)
            if options.failed is not None and route.failed:
                targets[options.failed].writelines(route.failed)
            if options.merged is None:
                return
            merged = (route.merged,) if route.merged is not None else ()
            if not merged and options.include_unmerged:
                merged = route.paired or ((route.singleton[1],) if route.singleton is not None else ())
            targets[options.merged].writelines(merged)
            if options.splitting:
                split_targets[-1].writelines(merged)
                counts[-1] += len(merged)

        yield write, products
        if options.splitting:
            for handle in split_targets:
                handle.close()
            by_stream = [_split_fastq(source, name, count, options, compression)
                         for source, name, count in zip(sources, streams, counts, strict=True)]
            active = {path for paths in by_stream for path in paths}
            suffixes = {path.name for path in streams}
            for path in options.split_directory.iterdir():
                prefix, dot, filename = path.name.partition(".")
                if dot and prefix.isdecimal() and filename in suffixes and path not in active and path not in products:
                    path.unlink()
            products.extend(path for paths in by_stream for path in paths)
