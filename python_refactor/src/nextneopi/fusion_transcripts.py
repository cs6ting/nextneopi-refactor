"""Choose fusion transcript partners using support across their exon boundaries."""

from bisect import bisect_left
from collections import defaultdict


def select_transcripts(consensus, point, models, *, donor):
    """Rank sense transcripts by observed exon overlap and a splice-site bonus."""
    if "|" not in consensus.sequence:
        return ()
    split = consensus.sequence.index("|") if donor else consensus.sequence.rindex("|")
    raw = consensus.coordinates[:split] if donor else consensus.coordinates[split + 1:]
    bases = [value for value in raw if value is not None]
    if not bases:
        return ()
    junction = bases[-1] if donor else bases[0]
    observed = sorted(bases)
    first, last = observed[0], observed[-1]
    sense = [model for model in models if model.chrom == point.chrom
             and model.reverse == ((point.direction == "upstream") == donor)]
    boundaries = sorted({edge - 1 for model in sense for exon in model.exons for edge in exon})
    scores, peaks, terminal = defaultdict(int), defaultdict(int), defaultdict(int)
    coding = set()
    for left, right in zip(boundaries, boundaries[1:]):
        if right < first or left >= last:
            continue
        begin, end = bisect_left(observed, left + 1), bisect_left(observed, right + 1)
        last_in_segment = observed[end - 1] if end > begin else last
        for model in sense:
            for index, (start, stop) in enumerate(sorted(model.exons)):
                if not start <= right < stop:
                    continue
                count = end - begin
                scores[model.name] += count
                if index in (0, len(model.exons) - 1):
                    terminal[model.name] += count
                if count and left < junction <= right:
                    if any(lo <= junction < hi for lo, hi, _ in model.cds):
                        coding.add(model.name)
                    if index and junction - start <= 2 or index < len(model.exons) - 1 and stop - 1 - junction <= 2:
                        scores[model.name] += 10
                peaks[model.name] = max(peaks[model.name], scores[model.name])
                missing = min(right, last) - max(last_in_segment + 1, left) + 1
                if missing < 0:
                    scores[model.name] = 0
                else:
                    scores[model.name] = max(0, scores[model.name] - missing)
    candidates = [(model, peaks[model.name], model.name in coding, terminal[model.name]) for model in sense
                  if peaks[model.name]]
    if not candidates:
        return ()
    maximum = max(row[1] for row in candidates)
    nc_terminal = max((r[3] for r in candidates if r[1] == maximum and not r[2]), default=0)
    coding = [r for r in candidates if r[2] and (r[1] == maximum or nc_terminal and r[3]
              and r[1] - r[3] >= maximum - nc_terminal)]
    chosen = coding if coding else [row for row in candidates if row[1] == maximum]
    top = max(row[1] for row in chosen)
    return tuple(sorted((r[0] for r in chosen if r[1] == top),
                        key=lambda tx: (tx.bounds[0] - tx.bounds[1], tx.name)))


def pick_fusion_protein(fasta, points, models, consensus, translate):
    """Choose the first in-frame pair among equally supported transcripts."""
    donors = select_transcripts(consensus, points[0], models[0], donor=True)
    acceptors = select_transcripts(consensus, points[1], models[1], donor=False)
    if not donors:
        return None, acceptors[0] if acceptors else None, None
    for donor in donors:
        for acceptor in acceptors or (None,):
            protein = translate(fasta, points, donor, acceptor, consensus)
            if protein is not None and protein[2] == "in-frame":
                return donor, acceptor, protein
    return donors[0], acceptors[0] if acceptors else None, translate(
        fasta, points, donors[0], acceptors[0] if acceptors else None, consensus)
