"""Estimate cross-sample contamination from tumor and matched-normal SNP read counts."""

from collections import defaultdict
from csv import DictReader
from dataclasses import dataclass
from itertools import accumulate
from math import copysign, floor, log, nan, sqrt
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, xlog1py, xlogy

from .mutect_evidence import gatk_number, staged_text


_MAF_CUTOFFS = tuple(accumulate((0.40, *([-0.04] * 10))))
_GOLDEN_SECTION = (3 - sqrt(5)) / 2


@dataclass(frozen=True)
class PileupSite:
    contig: str
    position: int
    reference: int
    alternate: int
    other: int
    frequency: float

    @property
    def depth(self) -> int:
        return self.reference + self.alternate + self.other


def load_pileups(path: Path) -> tuple[str, list[PileupSite]]:
    with path.open() as source:
        metadata = {}

        def data_lines():
            for line in source:
                if line.startswith("#<METADATA>"):
                    key, value = line.removeprefix("#<METADATA>").rstrip().split("=", 1)
                    metadata[key] = value
                elif not line.startswith("#"):
                    yield line

        covered = []
        for row in DictReader(data_lines(), delimiter="\t"):
            site = PileupSite(row["contig"], int(row["position"]), int(row["ref_count"]), int(row["alt_count"]),
                              int(row["other_alt_count"]), float(row["allele_frequency"]))
            if min(site.reference, site.alternate, site.other) < 0 or not 0 <= site.frequency <= 1:
                raise ValueError(f"{path}: invalid pileup at {site.contig}:{site.position}")
            if site.depth > 10:
                covered.append(site)
    if not metadata.get("SAMPLE"):
        raise ValueError(f"{path}: missing pileup sample name")
    if not covered:
        return metadata["SAMPLE"], []
    depths = [site.depth for site in covered]
    low, high = 0.5 * np.median(depths), 3 * np.mean(depths)
    return metadata["SAMPLE"], [site for site in covered if low < site.depth < high]


def kernel_subsample(size: int):
    """Repeat the fixed Java random draw used by the upstream kernel approximation."""
    state = 1216 ^ 0x5DEECE66D
    power_of_two = size & (size - 1) == 0
    for _ in range(100):
        while True:
            state = (state * 0x5DEECE66D + 11) & ((1 << 48) - 1)
            bits = state >> 17
            if power_of_two:
                yield (size * bits) >> 31
                break
            value = bits % size
            if bits - value + size - 1 < 1 << 31:
                yield value
                break


def persistent_minima(values: np.ndarray) -> list[int]:
    """Rank local minima by how high the curve rises before they meet a deeper minimum."""
    parent = np.full(len(values), -1, dtype=int)

    def root(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    ranked = []
    order = np.argsort(values, kind="stable")
    for index in order:
        neighbors = {root(i) for i in (index - 1, index + 1) if 0 <= i < len(values) and parent[i] != -1}
        if not neighbors:
            parent[index] = index
            continue
        lower = min(neighbors, key=lambda i: (values[i], i))
        parent[index] = lower
        for upper in neighbors - {lower}:
            ranked.append((values[index] - values[upper], int(upper)))
            parent[upper] = lower
    ranked.sort(key=lambda row: (-row[0], row[1]))
    return [int(order[0]), *(index for _, index in ranked)]


def find_breaks(fractions: np.ndarray) -> list[int]:
    size = len(fractions)
    window = 50
    if size < 2 * window:
        return []

    sample = fractions if size <= 100 else fractions[list(kernel_subsample(size))]
    u, singular_values, _ = np.linalg.svd(np.exp(-np.square(sample[:, None] - sample) / 0.05))
    cross_kernel = np.exp(-np.square(fractions[:, None] - sample) / 0.05)
    projection = cross_kernel @ (u / (np.sqrt(singular_values) + 1e-10))
    wrapped = np.concatenate((projection[-window + 1:], projection, projection[:window]))
    sums = np.vstack((np.zeros(projection.shape[1]), np.cumsum(wrapped, axis=0)))
    left = sums[window:window + size] - sums[:size]
    right = sums[2 * window:2 * window + size] - sums[window:window + size]
    # The trace terms cancel and both flanks have equal size.
    costs = -np.sum(np.square(left - right), axis=1) / (2 * window)
    candidates = sorted([i for i in persistent_minima(costs) if i not in (0, size - 1)][:10])

    base_sums = np.vstack((np.zeros(projection.shape[1]), np.cumsum(projection, axis=0)))

    def cost(start: int, end: int) -> float:
        total = base_sums[end] - base_sums[start]
        return -float(total @ total) / (end - start)

    boundaries = [0, *(i + 1 for i in candidates), size]
    best_score, best_breaks = float("inf"), []
    while True:
        counts = len(boundaries) - 2
        penalty = counts * (1 + log(size / (counts + 1e-10)))
        score = sum(cost(a, b) for a, b in zip(boundaries, boundaries[1:])) + penalty
        if score <= best_score:
            best_score, best_breaks = score, [i - 1 for i in boundaries[1:-1]]
        if not counts:
            return best_breaks
        def merge_cost(i: int) -> float:
            left, middle, right = boundaries[i - 1:i + 2]
            return cost(left, middle) + cost(middle, right) - cost(left, right)

        cheapest = max(range(1, len(boundaries) - 1), key=merge_cost)
        del boundaries[cheapest]


def genome_segments(sites: list[PileupSite]) -> list[list[PileupSite]]:
    contigs = defaultdict(list)
    for site in sites:
        contigs[site.contig].append(site)
    segments = []
    for members in contigs.values():
        members.sort(key=lambda site: site.position)
        heterozygous = [(i, site.alternate / site.depth) for i, site in enumerate(members)
                        if 0.1 <= site.alternate / site.depth <= 0.9]
        if heterozygous:
            indices, values = zip(*heterozygous, strict=True)
            fractions = np.array(values)
            cuts = [-1, *find_breaks(np.minimum(fractions, 1 - fractions)), len(indices) - 1]
            for begin, end in zip(cuts, cuts[1:]):
                segments.append(members[indices[begin + 1]:indices[end] + 1])
    return segments


class SegmentGenotypes:
    def __init__(self, sites: list[PileupSite]):
        self.sites = sites
        self.frequencies = np.array([site.frequency for site in sites])[:, None]
        self.alternate = np.array([site.alternate for site in sites])[:, None]
        self.reference = np.array([site.reference for site in sites])[:, None]
        f = self.frequencies
        with np.errstate(divide="ignore"):
            self.log_priors = np.log(np.hstack(((1 - f) ** 2, f * (1 - f), f * (1 - f), f ** 2)))

    def likelihoods(self, contamination: float, error_rate: float, maf: float) -> np.ndarray:
        sample = np.array([error_rate / 3, maf, 1 - maf, 1 - error_rate])
        ratios = np.clip((1 - contamination) * sample + contamination * self.frequencies, 0, 1)
        # The binomial coefficient is independent of all model parameters.
        return self.log_priors + xlogy(self.alternate, ratios) + xlog1py(self.reference, -ratios)

    def loss(self, contamination: float, error_rate: float, maf: float) -> float:
        return -float(logsumexp(self.likelihoods(contamination, error_rate, maf), axis=1).sum())


def error_rate(sites: list[PileupSite]) -> float:
    depth = sum(site.depth for site in sites)
    return 1.5 * sum(site.other for site in sites) / depth if depth else 0.0


def bounded_minimum(loss, lower: float, upper: float, initial: float, tolerance: float, evaluations: int):
    """Brent search with the same starting point and mixed tolerances as the upstream model."""
    best = previous = older = initial
    best_loss = previous_loss = older_loss = loss(initial)
    step = span = 0.0
    for _ in range(evaluations - 1):
        middle = (lower + upper) / 2
        limit = tolerance * (1 + abs(best))
        if abs(best - middle) <= 2 * limit - (upper - lower) / 2:
            break
        take_parabola = False
        if abs(span) > limit:
            cross = (best - previous) * (best_loss - older_loss)
            slope = (best - older) * (best_loss - previous_loss)
            numerator = (best - older) * slope - (best - previous) * cross
            denominator = 2 * (slope - cross)
            if denominator > 0:
                numerator = -numerator
            magnitude = abs(denominator)
            take_parabola = (magnitude * (lower - best) < numerator < magnitude * (upper - best)
                             and abs(numerator) < abs(0.5 * magnitude * span))
            span = step
        if take_parabola:
            step = numerator / magnitude
            point = best + step
            if min(point - lower, upper - point) < 2 * limit:
                step = limit if best <= middle else -limit
        else:
            span = (upper if best < middle else lower) - best
            step = _GOLDEN_SECTION * span

        point = best + copysign(max(abs(step), limit), step)
        value = loss(point)
        if value <= best_loss:
            if point < best:
                upper = best
            else:
                lower = best
            older, older_loss = previous, previous_loss
            previous, previous_loss = best, best_loss
            best, best_loss = point, value
        else:
            if point < best:
                lower = point
            else:
                upper = point
            if value <= previous_loss or previous == best:
                older, older_loss = previous, previous_loss
                previous, previous_loss = point, value
            elif value <= older_loss or older in (best, previous):
                older, older_loss = point, value
    return best, best_loss


def fit_genotypes(sites: list[PileupSite]) -> tuple[float, float, list[tuple[SegmentGenotypes, float]]]:
    error = error_rate(sites)
    models = [SegmentGenotypes(part) for part in genome_segments(sites)]
    count = sum(len(model.sites) for model in models)
    contamination = 0.0
    mafs = [0.5] * len(models)
    for _ in range(3):
        mafs = [bounded_minimum(lambda maf: model.loss(contamination, error, maf), 0.1, 0.5, 0.4, 0.01, 20)[0]
                for model in models]
        segments = list(zip(models, mafs, strict=True))
        for threshold in _MAF_CUTOFFS:
            eligible = [segment for segment in segments if segment[1] > threshold]
            if sum(len(model.sites) for model, _ in eligible) > 0.25 * count:
                break
        else:
            eligible = segments
        if eligible:
            def objective(mix: float) -> float:
                return sum(model.loss(mix, error, maf) for model, maf in eligible)

            estimates = [bounded_minimum(objective, 0.0, 0.5, starting, 1e-4, 30)
                         for starting in (0.02, 0.05, 0.1, 0.2)]
            contamination, _ = min(estimates, key=lambda value: value[1])
    return contamination, error, list(zip(models, mafs, strict=True))


def midpoint_root(function, lower: float, upper: float) -> float | None:
    while upper - lower > 1e-6:
        middle = (lower + upper) / 2
        sign = np.sign(function(lower))
        if sign == np.sign(function(upper)):
            return None
        if sign == np.sign(function(middle)):
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def estimate_fraction(sites: list[PileupSite], genotype_sites: list[PileupSite]) -> tuple[float, float]:
    contamination, genotype_error, segments = fit_genotypes(genotype_sites)
    tumor_error = error_rate(sites)
    likely_refs = [site for site in sites if site.alternate / site.depth < 0.15]
    cutoff = max(0.1, np.percentile([site.alternate / site.depth for site in likely_refs], 90, method="weibull")) if likely_refs else nan
    fallback = [site for site in likely_refs if site.alternate / site.depth <= cutoff]
    for threshold in _MAF_CUTOFFS:
        use_alt = threshold > 0.25
        if threshold > 0.20:
            genotype = 3 if use_alt else 0
            loci = set()
            for segment, maf in segments:
                if maf > threshold:
                    ll = segment.likelihoods(contamination, genotype_error, maf)
                    for site, score, total in zip(segment.sites, ll[:, genotype], logsumexp(ll, axis=1), strict=True):
                        if score - total > log(0.5):
                            loci.add((site.contig, site.position))
            homozygous = [site for site in sites if (site.contig, site.position) in loci]
        else:
            homozygous = fallback

        frequencies = [1 - site.frequency if use_alt else site.frequency for site in homozygous]
        weighted_depth = sum(f * site.depth for f, site in zip(frequencies, homozygous, strict=True))
        if not weighted_depth:
            continue
        opposite_depth = sum(site.reference if use_alt else site.alternate for site in homozygous)
        noise = floor(sum(site.depth for site in homozygous) * tumor_error / 3 + 0.5)
        raw = max(opposite_depth - noise, 0) / weighted_depth
        weighted_variance = sum(f * (1 - f) * site.depth ** 2 for f, site in zip(frequencies, homozygous, strict=True))

        def standard_error(mix: float) -> float:
            variance = weighted_depth * mix * (1 - mix) + weighted_variance * mix ** 2
            return sqrt(variance) / weighted_depth if variance >= 0 else nan

        upper = midpoint_root(lambda mix: mix - standard_error(mix) - raw, raw, 1.0)
        lower = midpoint_root(lambda mix: mix + standard_error(mix) - raw, 0.0, raw)
        uncertainty = max(upper - raw, raw - lower) if upper is not None and lower is not None else standard_error(raw)
        estimate = min(raw, 1.0)
        if uncertainty < estimate * 0.2 + 0.001 or threshold <= 0.20:
            return estimate, uncertainty
    return 0.0, 1.0


def write_contamination(tumor_pileups: Path, normal_pileups: Path | None, output: Path) -> None:
    sample, tumor = load_pileups(tumor_pileups)
    normal = load_pileups(normal_pileups)[1] if normal_pileups is not None else tumor
    estimate, uncertainty = estimate_fraction(tumor, normal)
    with staged_text(output) as stream:
        stream.write("sample\tcontamination\terror\n")
        stream.write(f"{sample}\t{gatk_number(estimate)}\t{gatk_number(uncertainty)}\n")
