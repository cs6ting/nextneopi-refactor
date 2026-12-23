"""Isolated TCR extension from the 11-column alignment export, before clone assembly.

Does not realign or re-rank the original targets. Only a unique germline hit
on the missing edge is supported. Ambiguous edits are left unchanged.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Mapping

MISSING = "region_not_covered"
# Default anchor point order. Trim counts are signed lengths, not coordinates.
BEGIN, END = 9, 18
TRIMS = {10, 13, 14, 17}


@dataclass(frozen=True)
class Span:
    start: int
    stop: int
    length: int
    left: int
    right: int
    mutations: str
    score: str

    @classmethod
    def parse(cls, field):
        if not field:
            return None
        parts = field.split("|")
        return cls(*map(int, parts[:5]), *parts[5:])

    def export(self):
        return "|".join(map(str, (self.start, self.stop, self.length, self.left,
                                  self.right, self.mutations, self.score)))


def _hit(row, panel, kind):
    names = row[f"all{kind}HitsWithScore"].split(",")
    name, _, score = names[0].rpartition("(")
    segment = panel.segments.get((row["topChains"], kind, name))
    if segment is None or segment.anchor is None:
        return None
    spans = [Span.parse(s) for s in row[f"all{kind}Alignments"].split(";")[0].split(",")]
    return segment, float(score.removesuffix(")")), spans, len(names) == 1


def _save(result, kind, spans):
    result[f"all{kind}Alignments"] = ",".join(s.export() if s else "" for s in spans)


def _qualities(targets, encoded):
    # Phred 11 is itself a comma. Use the lengths, never split on commas.
    result = []
    for i, target in enumerate(targets):
        if i:
            if not encoded.startswith(","):
                raise ValueError("Missing target quality separator")
            encoded = encoded[1:]
        n = len(target)
        if len(encoded) < n:
            raise ValueError("Truncated target qualities")
        result.append(encoded[:n])
        encoded = encoded[n:]
    if encoded:
        raise ValueError("Trailing target qualities")
    return result


def _complete(result, targets, qualities, points, i):
    result["targetSequences"] = ",".join(targets)
    result["targetQualities"] = ",".join(qualities)
    result["refPoints"] = ",".join(":".join(p) for p in points)
    if points[i][BEGIN] and points[i][END]:
        start, end = int(points[i][BEGIN]), int(points[i][END])
        if not 0 <= start < end <= len(targets[i]):
            raise ValueError("Invalid CDR3 coordinates")
        result["nSeqCDR3"] = targets[i][start:end]
        result["minQualCDR3"] = str(ord(min(qualities[i][start:end])) - 33)
    return result


def extend_alignment(row: Mapping[str, str], panel) -> Mapping[str, str]:
    """Return a new export row when extending, or the original if no safe edit exists."""
    preset = panel.preset
    if (not preset.extend_tcr or not row["topChains"].startswith("TR")
            or row["nSeqCDR3"] != MISSING
            or not row["allVHitsWithScore"] or not row["allJHitsWithScore"]):
        return row
    v, j = _hit(row, panel, "V"), _hit(row, panel, "J")
    if not v or not j or v[1] < preset.minimum_extend_v_score or j[1] < preset.minimum_extend_j_score:
        return row
    vseg, _, vs, single_v = v
    jseg, jscore, js, single_j = j
    end = jseg.anchor + 3
    targets = row["targetSequences"].split(",")
    points = [p.split(":") for p in row["refPoints"].split(",")]
    plans = []
    for i, (seq, x, y, anchors) in enumerate(zip(targets, vs, js, points, strict=True)):
        if x is None or y is None:
            continue
        if not anchors[BEGIN] and not x.left and x.start > vseg.anchor and single_v and single_j:
            plans.append(("V", i))
        if not anchors[END] and y.right == len(seq) and y.stop < end and single_j:
            plans.append(("J", i))
    if len(plans) != 1:
        return row
    kind, i = plans[0]
    x, y = vs[i], js[i]
    q = chr(33 + preset.extension_quality)
    qualities = _qualities(targets, row["targetQualities"])
    result = dict(row)
    if kind == "V":
        fill = vseg.sequence[vseg.anchor:x.start]
        n = len(fill)
        if n != x.start - vseg.anchor or x.length != len(vseg.sequence):
            return row
        vs[i] = replace(x, start=vseg.anchor, right=x.right+n)
        js[i] = replace(y, left=y.left+n, right=y.right+n)
        _save(result, "V", vs)
        _save(result, "J", js)
        targets[i] = fill + targets[i]
        qualities[i] = q*n + qualities[i]
        points[i] = [str(int(a)+n) if a and k not in TRIMS else a for k, a in enumerate(points[i])]
        points[i][BEGIN] = "0"
    elif y.length != len(jseg.sequence) or end > y.length:
        return row
    elif i+1 < len(js) and js[i+1] and js[i+1].start <= end <= js[i+1].stop:
        # Join split J evidence, even if CDR3Begin is still absent.
        mate = js[i+1]
        if (not single_v or len(js) != 2 or vs[i+1] or mate.left or mate.start < y.stop
                or y.mutations or mate.mutations or mate.length != y.length):
            return row
        fill = jseg.sequence[y.stop:mate.start]
        n = len(fill)
        shift = len(targets[i]) + n
        targets = [targets[i] + fill + targets[i+1]]
        qualities = [qualities[i] + q*n + qualities[i+1]]
        extra = n * panel.read_rules["J"].scoring[0]
        joined = replace(y, stop=mate.stop, right=shift+mate.right,
                         score=str(float(y.score)+float(mate.score)+extra))
        _save(result, "V", [x])
        _save(result, "J", [joined])
        result["allJHitsWithScore"] = f"{jseg.name}({jscore+extra:g})"
        points = [points[i][:END] + [str(int(a)+shift) if a else "" for a in points[i+1][END:]]]
    else:
        fill = jseg.sequence[y.stop:end]
        targets[i] += fill
        qualities[i] += q * len(fill)
        js[i] = replace(y, stop=end, right=len(targets[i]))
        _save(result, "J", js)
        points[i][END] = str(len(targets[i]))
    return _complete(result, targets, qualities, points, i)
