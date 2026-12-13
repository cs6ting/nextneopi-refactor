"""Read-only inference and feature calculations for published somatic EVS forests."""

from collections import Counter
from dataclasses import dataclass
import json
from math import isfinite, log, log10, sqrt
from pathlib import Path


SNV_FEATURES = (
    "SomaticSNVQualityAndHomRefGermlineGenotype", "NormalSampleRelativeTotalLocusDepth",
    "TumorSampleAltAlleleFraction", "RMSMappingQuality", "ZeroMappingQualityFraction",
    "TumorSampleStrandBias", "TumorSampleReadPosRankSum", "AlleleCountLogOddsRatio",
    "NormalSampleFilteredDepthFraction", "TumorSampleFilteredDepthFraction",
)
INDEL_FEATURES = (
    "SomaticIndelQualityAndHomRefGermlineGenotype", "TumorSampleReadPosRankSum",
    "TumorSampleLogSymmetricStrandOddsRatio", "IndelRepeatCount", "InterruptedHomopolymerLength",
    "RefRepeatCount", "RepeatUnitLength", "TumorSampleIndelNoiseLogOdds",
    "TumorNormalIndelAlleleLogOdds", "AlleleCountLogOddsRatio",
)


@dataclass(frozen=True)
class EVSModel:
    features: tuple[str, ...]
    trees: tuple[dict[str, tuple], ...]
    scale: float
    power: float
    cutoff: float

    @classmethod
    def load(cls, filename: str | Path, kind: str) -> "EVSModel":
        features = {"SNV": SNV_FEATURES, "INDEL": INDEL_FEATURES}[kind]
        with Path(filename).open() as source:
            model = json.load(source)["CalibrationModels"]["Somatic"][kind]
        if tuple(model["Features"]) != features or model["ModelType"] != "RandomForest":
            raise ValueError(f"Unexpected somatic {kind} EVS model or feature order")
        trees = []
        for tree in model["Model"]:
            nodes = {}
            for key, (left, right) in tree["tree"].items():
                if left == -1:
                    bad, good = tree["node_votes"][key]
                    nodes[key] = (bad / (bad + good),)
                else:
                    feature, limit = tree["decisions"][key]
                    if not 0 <= int(feature) < len(features):
                        raise ValueError("EVS tree references an unknown feature")
                    nodes[key] = (int(feature), float(limit), str(left), str(right))
            trees.append(nodes)
        if not trees:
            raise ValueError("An EVS forest must have at least one tree")
        return cls(features, tuple(trees), model["Calibration"]["Scale"],
                   model["Calibration"]["Power"], model["FilterCutoff"])

    def score(self, features: tuple[float, ...], normal_type: str) -> float:
        if len(features) != len(self.features) or not all(isfinite(x) for x in features):
            raise ValueError("EVS requires a finite value for each feature")
        if normal_type != "ref":
            return 0.0
        votes = 0.0
        for tree in self.trees:
            node = tree["0"]
            while len(node) != 1:
                feature, limit, left, right = node
                node = tree[left if features[feature] <= limit else right]
            votes += node[0]
        error = min(1.0, max(0.0, self.scale * (votes / len(self.trees)) ** self.power))
        return min(60.0, -10 * log10(error)) if error else 60.0

    def filters(self, score: float, normal_depth: int, tumor_depth: int) -> tuple[str, ...]:
        result = []
        if score < self.cutoff:
            result.append("LowEVS")
        if min(normal_depth, tumor_depth) < 2:
            result.append("LowDepth")
        return tuple(result) or ("PASS",)


def fraction(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def log_odds(normal_ref: int, normal_alt: int, tumor_ref: int, tumor_alt: int) -> float:
    return log((tumor_ref + .5) * (normal_alt + .5) / ((tumor_alt + .5) * (normal_ref + .5)))


def strand_log_odds(ref_strands: tuple[int, int], alt_strands: tuple[int, int]) -> float:
    rf, rr = ref_strands
    af, ar = alt_strands
    ratio = (rf + .5) * (ar + .5) / ((rr + .5) * (af + .5))
    return log(ratio + 1 / ratio)


def rank_sum(ref, alt) -> float:
    first, second = Counter(ref), Counter(alt)
    n1, n2 = sum(first.values()), sum(second.values())
    if not n1 or not n2:
        return 0.0
    r1 = r2 = seen = 0.0
    for key in sorted(first.keys() | second.keys()):
        count = first[key] + second[key]
        midrank = seen + (count + 1) / 2
        r1 += midrank * first[key]
        r2 += midrank * second[key]
        seen += count
    rank, size = (r2, n2) if r1 > r2 else (r1, n1)
    return (rank - size * (n1 + n2 + 1) / 2) / sqrt(n1 * n2 * (n1 + n2 + 1) / 12)


def _unit(sequence: bytes) -> bytes:
    return next((sequence[:size] for size in range(1, len(sequence) + 1)
                 if len(sequence) % size == 0 and sequence == sequence[:size] * (len(sequence) // size)), b"")


def indel_repeat_unit(deleted: bytes, inserted: bytes) -> bytes:
    unit = _unit(deleted or inserted)
    return b"" if deleted and inserted and _unit(inserted) != unit else unit


def _interrupted_run(reference: bytes, position: int) -> int:
    def length(first, second) -> int:
        counts = Counter()
        for direction in (first, second):
            for index in direction:
                base = reference[index]
                if (base not in counts and len(counts) == 2
                        or base in counts and (base == ord("N") or any(v > 1 for k, v in counts.items() if k != base))):
                    break
                counts[base] += 1
        return max(counts.values(), default=0)

    if not 0 <= position < len(reference):
        return 0
    up = range(position, -1, -1)
    down = range(position + 1, len(reference))
    return max(length(up, down), length(range(position, len(reference)), range(position - 1, -1, -1)))


def indel_context(reference: bytes, start: int, deleted: bytes, inserted: bytes) -> tuple[int, int, int, int]:
    end = start + len(deleted)
    unit = indel_repeat_unit(deleted, inserted)
    ihp = max(_interrupted_run(reference, point) for point in (start - 1, start, end - 1, end))
    if not unit:
        return 1, ihp, 1, 1
    width = len(unit)
    count = 0
    for position in range(start - width, -1, -width):
        if reference[position:position + width] != unit:
            break
        count += 1
    for position in range(end, len(reference) - width + 1, width):
        if reference[position:position + width] != unit:
            break
        count += 1
    return count + len(inserted) // width, ihp, count + len(deleted) // width, width
