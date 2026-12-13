"""Refresh mismatch, edit-distance and mismatch-quality tags on sorted BAM records."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam


_BLOCK_SIZE = 1 << 20
_SHARD_SIZE = 1 << 24
_IUPAC = frozenset("ACGTMRWSYKVHDBN")


def annotate_read(read: pysam.AlignedSegment, fetch) -> None:
    if read.is_unmapped:
        return
    bases = (read.query_sequence or "").upper()
    qualities = read.query_qualities
    reference_pos, read_pos = read.reference_start, 0
    matches = distance = mismatch_quality = 0
    edits = []
    for operation, length in read.cigartuples or ():
        if operation in (0, 7, 8):
            reference = fetch(read.reference_name, reference_pos, reference_pos + length)
            normalized = reference.upper()
            block = bases[read_pos:read_pos + length]
            if len(reference) != length or len(block) != length:
                raise ValueError(f"Invalid aligned block for {read.query_name}")
            if block == normalized:
                matches += length
            else:
                for offset, (base, ref_base) in enumerate(zip(block, normalized, strict=True)):
                    if base == ref_base or (base not in _IUPAC and ref_base not in _IUPAC):
                        matches += 1
                    else:
                        edits.extend((str(matches), reference[offset]))
                        matches = 0
                        distance += 1
                        if qualities is not None:
                            mismatch_quality += qualities[read_pos + offset]
            read_pos += length
            reference_pos += length
        elif operation == 2:
            reference = fetch(read.reference_name, reference_pos, reference_pos + length)
            edits.extend((str(matches), "^", reference))
            matches = 0
            distance += length
            reference_pos += length
        elif operation in (1, 4):
            read_pos += length
            if operation == 1:
                distance += length
        elif operation == 3:
            reference_pos += length
    edits.append(str(matches))
    read.set_tag("NM", distance)
    read.set_tag("MD", "".join(edits))
    if qualities is not None:
        read.set_tag("UQ", mismatch_quality)


def _write_tags(input_bam, reference, output, *, index=None, regions=()):
    with (pysam.FastaFile(str(reference)) as fasta,
          pysam.AlignmentFile(str(input_bam), "rb", index_filename=str(index) if index else None) as source,
          pysam.AlignmentFile(str(output), "wb", template=source) as target):
        @lru_cache(maxsize=2)
        def reference_block(contig: str, start: int) -> str:
            return fasta.fetch(contig, start, min(start + _BLOCK_SIZE, fasta.get_reference_length(contig)))

        def fetch(contig: str, start: int, end: int) -> str:
            left = start // _BLOCK_SIZE * _BLOCK_SIZE
            if end <= left + _BLOCK_SIZE:
                return reference_block(contig, left)[start - left:end - left]
            return fasta.fetch(contig, start, end)

        def records():
            if not regions:
                yield from source.fetch(until_eof=True)
            for contig, start, end in regions:
                if contig == "*":
                    yield from source.fetch("*")
                else:
                    yield from (read for read in source.fetch(contig, start, end) if read.reference_start >= start)

        for read in records():
            annotate_read(read, fetch)
            target.write(read)
    return output


def annotate_bam(input_bam: Path, reference: Path, output: Path, threads: int) -> None:
    """Write a coordinate BAM and its index, preserving record order within coordinate windows."""
    with pysam.AlignmentFile(str(input_bam), "rb") as source:
        if source.header.get("HD", {}).get("SO") != "coordinate":
            raise ValueError(f"{input_bam}: expected a coordinate-sorted BAM")
        contigs = tuple(zip(source.references, source.lengths, strict=True))

    with TemporaryDirectory(prefix=".alignment-tags-", dir=output.parent) as temporary:
        scratch = Path(temporary)
        result = scratch / output.name
        index = result.with_suffix(".bai")
        if threads == 1:
            _write_tags(input_bam, reference, result)
        else:
            source_index = scratch / "input.csi"
            pysam.index("-@", str(threads), "-c", "-o", str(source_index), str(input_bam), catch_stdout=False)
            regions = [(contig, start, min(length, start + _SHARD_SIZE)) for contig, length in contigs
                       for start in range(0, length, _SHARD_SIZE)]
            batches = []
            batch, bases = [], 0
            for part in regions:
                span = part[2] - part[1]
                if batch and bases + span > _SHARD_SIZE:
                    batches.append(batch)
                    batch, bases = [], 0
                batch.append(part)
                bases += span
            if batch:
                batches.append(batch)
            batches.append([("*", 0, 0)])
            with ProcessPoolExecutor(max_workers=threads, mp_context=get_context("spawn")) as workers:
                tasks = [workers.submit(_write_tags, input_bam, reference, scratch / f"{number:06}.bam",
                                        index=source_index, regions=batch) for number, batch in enumerate(batches)]
                parts = [task.result() for task in tasks]
            pysam.cat("--no-PG", "-o", str(result), *map(str, parts), catch_stdout=False)
            for part in parts:
                part.unlink()
        pysam.index("-@", str(threads), "-o", str(index), str(result), catch_stdout=False)
        result.replace(output)
        index.replace(output.with_suffix(".bai"))
