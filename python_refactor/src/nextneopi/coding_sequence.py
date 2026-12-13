"""Translate standard-code coding sequences with IUPAC ambiguity."""

from functools import lru_cache
from itertools import product


CODE = dict(zip(("".join(codon) for codon in product("TCAG", repeat=3)),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", strict=True))
MITO_CODE = {**CODE, "ATA": "M", "TGA": "W", "AGA": "*", "AGG": "*"}
BASES = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "W": "AT", "S": "CG",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT", "X": "ACGT",
}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNX", "TGCAYRSWMKVHDBNX")


@lru_cache(maxsize=4096)
def _amino_acid(codon: str, mitochondrial: bool) -> str:
    code = MITO_CODE if mitochondrial else CODE
    if codon in code:
        return code[codon]
    if codon == "---":
        return "-"
    try:
        acids = {code["".join(codes)] for codes in product(*(BASES[char] for char in codon))}
    except KeyError as exc:
        raise ValueError(f"Invalid coding codon {codon!r}") from exc
    if len(acids) == 1:
        return acids.pop()
    if acids == {"D", "N"}:
        return "B"
    if acids == {"E", "Q"}:
        return "Z"
    if acids == {"I", "L"}:
        return "J"
    return "X"


def translate(sequence: str, *, to_stop: bool = False, mitochondrial: bool = False) -> str:
    sequence = sequence.upper().replace("U", "T")
    result = []
    for pos in range(0, len(sequence) - 2, 3):
        residue = _amino_acid(sequence[pos:pos + 3], mitochondrial)
        if to_stop and residue == "*":
            break
        result.append(residue)
    return "".join(result)
