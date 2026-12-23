"""Resolve MiXCR contig features against the clone's germline guide coordinates."""

import re


_ANCHOR = re.compile(r"([A-Za-z][A-Za-z0-9]*)(?:\(([+-]?\d+)\))?")
_FEATURE = re.compile(r"([A-Za-z][A-Za-z0-9]*)(?:\(([+-]?\d+),\s*([+-]?\d+)\))?")
_FEATURES = {
    "V5UTR": (("V5UTRBeginTrimmed", "L1Begin"),),
    "V5UTRGermline": (("UTR5Begin", "L1Begin"),),
    "L1": (("L1Begin", "L1End"),), "L2": (("L2Begin", "FR1Begin"),),
    "VIntron": (("L1End", "L2Begin"),),
    "VGene": (("UTR5Begin", "VEnd"),), "VRegion": (("FR1Begin", "VEnd"),),
    "VRegionTrimmed": (("FR1Begin", "VEndTrimmed"),),
    "VExon2": (("L2Begin", "VEnd"),), "VExon2Trimmed": (("L2Begin", "VEndTrimmed"),),
    "VTranscript": (("UTR5Begin", "L1End"), ("L2Begin", "VEnd")),
    "VTranscriptWithout5UTR": (("L1Begin", "L1End"), ("L2Begin", "VEnd")),
    "VDJTranscript": (("UTR5Begin", "L1End"), ("L2Begin", "FR4End")),
    "VDJTranscriptWithout5UTR": (("L1Begin", "L1End"), ("L2Begin", "FR4End")),
    "VDJRegion": (("FR1Begin", "FR4End"),),
    "VCDR3Part": (("CDR3Begin", "VEndTrimmed"),),
    "DCDR3Part": (("DBeginTrimmed", "DEndTrimmed"),),
    "JCDR3Part": (("JBeginTrimmed", "FR4Begin"),),
    "VJJunction": (("VEndTrimmed", "JBeginTrimmed"),),
    "VDJunction": (("VEndTrimmed", "DBeginTrimmed"),),
    "DJJunction": (("DEndTrimmed", "JBeginTrimmed"),),
    "DRegion": (("DBegin", "DEnd"),), "JRegion": (("JBegin", "FR4End"),),
    "JRegionTrimmed": (("JBeginTrimmed", "FR4End"),),
    "CRegion": (("CBegin", "CEnd"),), "CExon1": (("CBegin", "CExon1End"),),
}
_FRAMEWORKS = ("FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4")
for _left, _right in zip(_FRAMEWORKS, (*_FRAMEWORKS[1:], ""), strict=True):
    _FEATURES[_left] = ((f"{_left}Begin", f"{_right}Begin" if _right else "FR4End"),)

_ALIASES = (("CDR3End", "FR4Begin"), ("FR3End", "CDR3Begin"), ("CDR2End", "FR3Begin"),
            ("FR2End", "CDR2Begin"), ("CDR1End", "FR2Begin"), ("FR1End", "CDR1Begin"),
            ("VIntronBegin", "L1End"), ("VIntronEnd", "L2Begin"), ("V5UTREnd", "L1Begin"),
            ("L2End", "FR1Begin"))


def parse_regions(value):
    if value is None:
        return ()
    expressions = (value,) if isinstance(value, str) else value
    if not isinstance(expressions, (tuple, list)):
        raise ValueError("MiXCR contig regions must be a feature expression or a list of feature expressions")
    regions = []
    for expression in expressions:
        if not isinstance(expression, str):
            raise ValueError(f"Invalid MiXCR contig region {expression!r}")
        for raw in re.split(r"[+,](?![^()]*\))", expression):
            expression_part = raw.strip()
            if expression_part.startswith("{") and expression_part.endswith("}"):
                bounds = expression_part[1:-1].split(":")
                anchors = [_ANCHOR.fullmatch(bound.strip()) for bound in bounds]
                if len(anchors) != 2 or not all(anchors):
                    raise ValueError(f"Invalid MiXCR reference point interval {expression_part!r}")
                left, right = anchors
                regions.append((left[1], int(left[2] or 0), right[1], int(right[2] or 0)))
            elif (feature := _FEATURE.fullmatch(expression_part)) is not None and (
                feature[1] in _FEATURES or feature[1] == "ShortCDR3"
            ):
                parts = _FEATURES["CDR3" if feature[1] == "ShortCDR3" else feature[1]]
                for index, (start, stop) in enumerate(parts):
                    first = (int(feature[2] or 0) + 3 * (feature[1] == "ShortCDR3")) if index == 0 else 0
                    last = (int(feature[3] or 0) - 3 * (feature[1] == "ShortCDR3")) if index == len(parts) - 1 else 0
                    regions.append((start, first, stop, last))
            else:
                raise ValueError(f"Unsupported MiXCR contig feature {expression_part!r}")
    return tuple(regions)


def includes_cdr3(regions):
    """One region must include the entire CDR3, even before read positions are known."""
    aliases = dict(_ALIASES)
    preceding = {"UTR5Begin", "V5UTRBeginTrimmed", "L1Begin", "L1End", "L2Begin",
                 "FR1Begin", "CDR1Begin", "FR2Begin", "CDR2Begin", "FR3Begin"}
    following = {"FR4End", "CBegin", "CExon1End", "CEnd"}
    for first, start_offset, last, end_offset in regions:
        first, last = aliases.get(first, first), aliases.get(last, last)
        if ((first in preceding or first == "CDR3Begin" and start_offset <= 0)
                and (last in following or last == "FR4Begin" and end_offset >= 0)):
            return True
    return False


def resolve_regions(regions, points):
    anchors = dict(points)
    for left, right in _ALIASES:
        if left in anchors or right in anchors:
            value = anchors.get(left, anchors.get(right))
            anchors.setdefault(left, value)
            anchors.setdefault(right, value)
    intervals = []
    for first, first_offset, last, last_offset in regions:
        if first not in anchors or last not in anchors:
            intervals.append(None)
            continue
        lo, hi = anchors[first] + first_offset, anchors[last] + last_offset
        intervals.append((lo, hi) if lo < hi else None)
    return tuple(intervals)
