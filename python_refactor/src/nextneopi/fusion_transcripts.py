"""Choose fusion transcript partners using support across their exon boundaries."""

from bisect import bisect_left
from collections import defaultdict


def _arm(consensus, donor):
    """Keep gap markers and repeated coordinates in transcript order."""
    split = consensus.sequence.index("|") if donor else consensus.sequence.rindex("|")
    raw = consensus.coordinates[:split] if donor else consensus.coordinates[split + 1:]
    bases = tuple(-1 if value is None else value for value in raw)
    step = -1 if donor else 1
    edge = len(bases) - 1 if donor else 0
    while 0 <= edge < len(bases) and bases[edge] == -1:
        edge += step
    if not 0 <= edge < len(bases):
        return (), None
    bases = bases[:edge + 1] if donor else bases[edge:]
    if bases[0] > bases[-1]:
        bases = bases[::-1]
        donor = not donor
    return bases, len(bases) - 1 if donor else 0


def _best_transcripts(models, peaks, terminal, coding):
    # Original iterates an unordered pointer map. Use first exon-index
    # encounter order here, with annotation order as the final ID tie break.
    chosen = []
    for key, peak in peaks.items():
        if not chosen:
            chosen.append(key)
            continue
        best = chosen[0]
        if peak == peaks[best] and (key in coding) == (best in coding):
            chosen.append(key)
            continue
        # Both operands are unsigned even if a score decayed before its peak.
        utr_adjusted = (terminal[key] and terminal[best]
                        and (peak - terminal[key]) % (1 << 32) >= (peaks[best] - terminal[best]) % (1 << 32))
        if peak > peaks[best] or (best not in coding and key in coding and (peak == peaks[best] or utr_adjusted)):
            chosen = [key]
    if not chosen or not peaks[chosen[0]]:
        return ()
    return tuple(models[i] for i in sorted(chosen, key=lambda i: (models[i].bounds[0] - models[i].bounds[1], i)))


def select_transcripts(consensus, point, models, *, donor, exon_boundaries=None):
    """Walk the annotation intervals in the order used by get_transcripts."""
    if "|" not in consensus.sequence:
        return ()
    bases, junction = _arm(consensus, donor)
    if not bases:
        return ()
    models = [model for model in models if model.chrom == point.chrom
              and model.reverse == ((point.direction == "upstream") == donor)]
    if not models:
        return ()
    boundaries = (exon_boundaries(point.chrom) if exon_boundaries is not None else
                  sorted({edge - 1 for model in models for exon in model.exons for edge in exon}))
    # Neighbouring genes also split an interval in the contig-wide index.
    # Materialize only the intervals reached by exons of the requested gene.
    first = bisect_left(boundaries, bases[0])
    intervals = defaultdict(list)
    for key, model in enumerate(models):
        for index, (start, stop) in enumerate(sorted(model.exons, key=lambda e: (e[1], e[0]))):
            begin = max(first, bisect_left(boundaries, start))
            end = bisect_left(boundaries, stop)
            for block in range(begin, end):
                intervals[block].append((key, index, start, stop))
    scores, peaks, terminal = defaultdict(int), {}, defaultdict(int)
    coding = set()
    cursor = 0
    for block in sorted(intervals):
        right = boundaries[block]
        left = boundaries[block - 1] if block else intervals[block][0][2] - 1
        # Consume intervening empty annotation regions, including control characters.
        if block > first:
            while cursor < len(bases) and bases[cursor] <= left:
                cursor += 1
        if cursor == len(bases):
            break
        last = bases[-1]
        while cursor < len(bases) and bases[cursor] <= right:
            base = bases[cursor]
            for key, index, start, stop in intervals[block]:
                if not start <= base < stop:
                    continue
                last = base
                scores[key] += 1
                final = len(models[key].exons) - 1
                if index in (0, final):
                    terminal[key] += 1
                if cursor == junction:
                    if any(lo <= base < hi for lo, hi, _ in models[key].cds):
                        coding.add(key)
                    if (index and base - start <= 2) or (index < final and stop - 1 - base <= 2):
                        scores[key] += 10
            cursor += 1
        missing = (min(right, bases[-1]) - max(last + 1, left) + 1) % (1 << 32)
        for key, _, _, _ in intervals[block]:
            peaks[key] = max(peaks.get(key, 0), scores[key])
            scores[key] -= min(missing, scores[key])
    return _best_transcripts(models, peaks, terminal, coding)


def pick_fusion_protein(fasta, points, models, consensus, translate, *, exon_boundaries=None):
    """Choose the first in-frame pair among equally supported transcripts."""
    donors = select_transcripts(consensus, points[0], models[0], donor=True,
                                exon_boundaries=exon_boundaries)
    acceptors = select_transcripts(consensus, points[1], models[1], donor=False,
                                   exon_boundaries=exon_boundaries)
    if not donors:
        return None, acceptors[0] if acceptors else None, None
    for donor in donors:
        for acceptor in acceptors or (None,):
            protein = translate(fasta, points, donor, acceptor, consensus)
            if protein is not None and protein[2] == "in-frame":
                return donor, acceptor, protein
    # get_transcripts repeats the first tied hit at the end of each list.
    return donors[0], acceptors[0] if acceptors else None, translate(
        fasta, points, donors[0], acceptors[0] if acceptors else None, consensus)
