"""Per-molecule short-read statistics, kept separate from collapsed SJ counts."""
from collections import Counter
from datetime import datetime
import json
from time import time


class MappingStats(Counter):
    def read(self, width, reason):
        self["reads"] += 1
        self["bases"] += width
        # mappedFilter runs before chimera detection. A rescued chimera may
        # also have a failed ordinary mapping, so these are not partitions.
        if reason is not None:
            self[("other", "short", "mismatch", "excess")[int(reason)]] += 1

    def transcript(self, transcript, width):
        self["unique"] += 1
        self["mismatches"] += transcript.edits
        length = sum(exon.length for exon in transcript.exons)
        self["mapped"] += length
        self["portion"] += length / width
        for left, right in zip(transcript.exons, transcript.exons[1:]):
            if right.op == 1:
                self["insertions"] += 1
                self["inserted"] += right.q - left.end
            elif right.op == 2 or getattr(right, "short_annotated_gap", False):
                self["deletions"] += 1
                self["deleted"] += right.g - left.stop
            if right.op == 3:
                self[f"motif{right.motif}"] += 1
                self["annotated"] += int(right.annotated)

    def save(self, path):
        path.write_text(json.dumps(self, sort_keys=True) + "\n")

    def summary(self, stream, started, mapping, finished):
        def field(name, value):
            print(f"{name + ' |':>49}\t{value}", file=stream)

        def heading(name):
            print(f"{name:>49}", file=stream)

        def percent(value, total):
            # Stats.cpp divides before multiplying. The order affects
            # rounding at the final displayed decimal place.
            return f"{value / total * 100 if total else 0:.2f}%"

        def average(value, total):
            return f"{value / total if total else 0:.2f}"

        n = self["reads"]
        for label, stamp in (("Started job on", started), ("Started mapping on", mapping), ("Finished on", finished)):
            field(label, datetime.fromtimestamp(stamp).strftime("%b %d %H:%M:%S"))
        seconds = finished - mapping
        field("Mapping speed, Million of reads per hour", f"{n / 1e6 / seconds * 3600 if seconds else 0:.2f}")
        print(file=stream)
        field("Number of input reads", n)
        field("Average input read length", self["bases"] // n if n else 0)
        heading("UNIQUE READS:")
        field("Uniquely mapped reads number", self["unique"])
        field("Uniquely mapped reads %", percent(self["unique"], n))
        field("Average mapped length", average(self["mapped"], self["unique"]))
        motifs = [self[f"motif{i}"] for i in range(7)]
        field("Number of splices: Total", sum(motifs))
        field("Number of splices: Annotated (sjdb)", self["annotated"])
        for index, name in enumerate(("GT/AG", "GC/AG", "AT/AC")):
            field("Number of splices: " + name, sum(motifs[2 * index + 1:2 * index + 3]))
        field("Number of splices: Non-canonical", motifs[0])
        field("Mismatch rate per base, %", percent(self["mismatches"], self["mapped"]))
        for name, count, length in (("Deletion", "deletions", "deleted"), ("Insertion", "insertions", "inserted")):
            field(name + " rate per base", percent(self[length], self["mapped"]))
            field(name + " average length", average(self[length], self[count]))
        heading("MULTI-MAPPING READS:")
        for key, label in (("multiple", "multiple loci"), ("excess", "too many loci")):
            field("Number of reads mapped to " + label, self[key])
            field("% of reads mapped to " + label, percent(self[key], n))
        heading("UNMAPPED READS:")
        for key, label in (("mismatch", "too many mismatches"), ("short", "too short"), ("other", "other")):
            field("Number of reads unmapped: " + label, self[key])
            field("% of reads unmapped: " + label, percent(self[key], n))
        heading("CHIMERIC READS:")
        field("Number of chimeric reads", self["chimeric"])
        field("% of chimeric reads", percent(self["chimeric"], n))


class MappingProgress:
    """STAR progress for a single producer or completed input batches."""

    def __init__(self, destination, mapping):
        self.destination = destination
        self.mapping = self.last = mapping
        self.completed = MappingStats()
        with destination.open("w") as stream:
            for labels in (("Time", "Speed", "Read", "Read", "Mapped", "Mapped", "Mapped", "Mapped",
                            "Unmapped", "Unmapped", "Unmapped", "Unmapped"),
                           ("", "M/hr", "number", "length", "unique", "length", "MMrate", "multi",
                            "multi+", "MM", "short", "other")):
                print("".join(f"{label:>{width}}" for label, width in
                              zip(labels, (15, 9, 12) + (9,) * 9, strict=True)), file=stream)

    def batch(self, shard):
        self.completed.update(json.loads(shard.with_suffix(".stats.json").read_text()))
        self.report(self.completed)

    def report(self, stats):
        now = int(time())
        n = stats["reads"]
        if not n or now - self.last < 60:
            return
        unique, mapped = stats["unique"], stats["mapped"]
        rates = ("multiple", "excess", "mismatch", "short", "other")
        with self.destination.open("a") as stream:
            print(f"{datetime.fromtimestamp(now):%b %d %H:%M:%S}"
                  f"{n / 1e6 / (now - self.mapping) * 3600:9.1f}{n:12d}{stats['bases'] // n:9d}"
                  f"{unique / n * 100:8.1f}%{mapped / unique if unique else 0:9.1f}"
                  f"{stats['mismatches'] / mapped * 100 if mapped else 0:8.1f}%"
                  + "".join(f"{stats[key] / n * 100:8.1f}%" for key in rates), file=stream)
        self.last = now

    def finish(self, stats):
        self.report(stats)
        with self.destination.open("a") as stream:
            print("ALL DONE!", file=stream)


def write_mapping_summary(shards, destination, started, mapping, *, progress=None):
    totals = MappingStats()
    for shard in shards:
        totals.update(json.loads(shard.with_suffix(".stats.json").read_text()))
    if progress is not None:
        progress.finish(totals)
    with destination.open("w") as stream:
        totals.summary(stream, started, mapping, int(time()))
