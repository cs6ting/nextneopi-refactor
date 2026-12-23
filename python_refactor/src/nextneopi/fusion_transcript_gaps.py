"""Reference completion of the outer arms of an Arriba fusion consensus."""

from dataclasses import replace

from .fusion_reference import COMPLEMENT


def _fill_arm(fasta, model, sequence, coordinates, donor, tandem):
    """Walk from the outer end towards the junction on either transcript arm."""
    if model is None or not model.exons or not sequence or model.chrom not in fasta.references:
        return sequence, coordinates
    # The acceptor is traversed in reverse transcript order. Keep each coordinate
    # paired with its base and restore the published orientation on return.
    step = 1 if donor else -1
    sequence, coordinates = sequence[::step], coordinates[::step]
    ascending = donor != model.reverse
    exons = sorted(model.exons, reverse=not ascending)
    start, stop = model.bounds
    outer = start if ascending else stop - 1
    gap = sequence.rfind("...")
    imprecise = gap > 0 and gap + 3 == len(sequence)
    anchor = gap - 1 if imprecise else gap + 3 if gap >= 0 else 0
    if not imprecise and (anchor >= len(coordinates) or coordinates[anchor] is None
                          or not start < coordinates[anchor] < stop - 1):
        trim = next((i for i, position in enumerate(coordinates)
                     if position is not None and start <= position < stop), 0)
        sequence, coordinates = sequence[trim:], coordinates[trim:]
    else:
        hit = next(((i, j) for i in range(anchor, len(coordinates)) if coordinates[i] is not None
                    for j, (lo, hi) in enumerate(exons) if lo <= coordinates[i] < hi), None)
        if hit is None:
            return sequence[::step], coordinates[::step]
        anchor, exon_index = hit
        if imprecise:
            # Both branches in output_fusions.cpp exclude the transcript's last
            # exon (in transcript order), even on the 3' side.
            if tandem or exon_index == (len(exons) - 1 if donor else 0):
                return sequence[::step], coordinates[::step]
            anchor = len(sequence)
        pieces, positions = ["(" if donor else ")"], [None]
        for i, (lo, hi) in enumerate(exons[:exon_index + 1]):
            if i:
                pieces.append("___")
                positions.extend((None,) * 3)
            if i == exon_index and not imprecise:
                if ascending:
                    hi = coordinates[anchor]
                else:
                    lo = coordinates[anchor] + 1
            if hi <= lo:
                continue
            bases = fasta.fetch(model.chrom, lo, hi).upper()
            if model.reverse:
                bases = bases.translate(COMPLEMENT)
            pieces.append(bases if ascending else bases[::-1])
            positions.extend(range(lo, hi) if ascending else range(hi - 1, lo - 1, -1))
        sequence = "".join(pieces) + (")" if donor else "(") + sequence[anchor:]
        coordinates = (*positions, None, *coordinates[anchor:])
    boundary = 1 if sequence.startswith(("(", ")")) else 0
    if boundary < len(coordinates) and coordinates[boundary] == outer:
        sequence = ("^" if donor else "$") + sequence
        coordinates = (None, *coordinates)
    return sequence[::step], coordinates[::step]


def fill_transcript_gaps(fasta, consensus, donor, acceptor, tandem=False):
    """Preserve inserted junction sequence and work from the unfilled consensus for every pair."""
    sequence, coords = consensus.sequence, consensus.coordinates
    if "|" not in sequence:
        return consensus
    a, b = sequence.index("|"), sequence.rindex("|") + 1
    left, left_coords = _fill_arm(fasta, donor, sequence[:a], coords[:a], True, tandem)
    right, right_coords = _fill_arm(fasta, acceptor, sequence[b:], coords[b:], False, tandem)
    return replace(consensus, sequence=left + sequence[a:b] + right,
                   coordinates=left_coords + coords[a:b] + right_coords)
