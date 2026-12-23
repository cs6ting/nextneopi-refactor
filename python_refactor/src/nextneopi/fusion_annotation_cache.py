"""Optional persisted GTF annotation and bin index for the native fusion caller."""

from collections import defaultdict
from contextlib import contextmanager
import gc
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import active_count
from zlib import error as CompressionError

from .fusion_gtf import FusionTranscript


def _reference_stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _cache_key(path, stamp, context=None):
    digest = sha256(json.dumps((str(path), stamp, context)).encode())
    for name in ("fusion_annotation_cache.py", "fusion_gtf.py", "fusion_breakpoints.py", "transcript_consequences.py", "cis_splice.py"):
        digest.update(Path(__file__).with_name(name).read_bytes())
    return digest.hexdigest()


def _transcript_record(model):
    return (model.chrom, model.strand, model.name, model.metadata, sorted(model.tags),
            model.exons, model.cds, model.stops, model.mature_mirna,
            model.cache_symbol_source, model.cache_hgnc_id)


def _transcript_model(record):
    chrom, strand, name, meta, tags, exons, cds, stops, mature_mirna, symbol_source, hgnc = record
    return FusionTranscript(chrom, strand, name, meta, set(tags), list(map(tuple, exons)), list(map(tuple, cds)),
                           list(map(tuple, stops)), tuple(map(tuple, mature_mirna)), symbol_source, hgnc)


def _read_cache(entry, key):
    with gzip.open(entry, "rt", encoding="utf-8") as stream:
        signature, group_count, bin_count = json.loads(stream.readline())
        if signature != key or not all(isinstance(n, int) and n >= 0 for n in (group_count, bin_count)):
            raise ValueError("Invalid fusion annotation cache header")
        by_gene = defaultdict(list)
        for _ in range(group_count):
            gene, records = json.loads(stream.readline())
            by_gene[tuple(gene)] = [_transcript_model(record) for record in records]
        genes = list(by_gene)
        bins = defaultdict(list)
        for _ in range(bin_count):
            chrom, bucket, intervals = json.loads(stream.readline())
            bins[chrom, bucket] = [(start, end, genes[index]) for start, end, index in intervals]
        if stream.read(1):
            raise ValueError("Unexpected fusion annotation cache records")
    return bins, by_gene


def _write_cache(entry, key, bins, by_gene):
    entry.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(dir=entry.parent, delete=False) as sink:
            temporary = Path(sink.name)
            with gzip.open(sink, "wt", encoding="utf-8", compresslevel=1) as target:
                target.write(json.dumps((key, len(by_gene), len(bins))) + "\n")
                for gene, models in by_gene.items():
                    target.write(json.dumps((gene, [_transcript_record(model) for model in models])) + "\n")
                indexes = {gene: i for i, gene in enumerate(by_gene)}
                for (chrom, bucket), intervals in bins.items():
                    target.write(json.dumps((chrom, bucket, [(a, b, indexes[g]) for a, b, g in intervals])) + "\n")
        temporary.replace(entry)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


@contextmanager
def _defer_index_collection():
    # Transcript models and index buckets are acyclic. Repeated collections
    # traverse the growing index during construction without freeing its objects.
    defer = gc.isenabled() and active_count() == 1
    if defer:
        gc.disable()
    try:
        yield
    finally:
        if defer:
            gc.enable()


def cached_gene_annotation(gtf, directory, build, *, context=None):
    if directory is None:
        # The default uncached path builds the same acyclic annotation as
        # a cache miss. Do not rescan millions of live records during input.
        with _defer_index_collection():
            return build(gtf)
    gtf = Path(gtf).absolute()
    stamp = _reference_stamp(gtf)
    key = _cache_key(gtf, stamp, context)
    entry = Path(directory) / f"fusion-index-{key}.jsonl.gz"
    try:
        with _defer_index_collection():
            annotation = _read_cache(entry, key)
        if _reference_stamp(gtf) == stamp:
            return annotation
    except (OSError, EOFError, ValueError, TypeError, IndexError, CompressionError):
        pass

    with _defer_index_collection():
        annotation = build(gtf)
    if _reference_stamp(gtf) == stamp:
        try:
            _write_cache(entry, key, *annotation)
        except OSError:
            # A missing or unwritable cache does not prevent uncached calling.
            pass
    return annotation
