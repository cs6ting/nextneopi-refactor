"""Decode release-provided protein consequence metadata for VEP tables."""

from base64 import b64decode
from functools import lru_cache
from gzip import decompress
import re
from struct import unpack_from


_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_SIFT = ("tolerated", "deleterious", "tolerated_low_confidence", "deleterious_low_confidence")
_POLYPHEN = ("probably_damaging", "possibly_damaging", "benign", "unknown")
PROTEIN_DATA = ("SIFT_MATRIX", "POLYPHEN_MATRIX", "PROTEIN_DOMAINS", "NCRNA_STRUCTURE")
PROTEIN_COLUMNS = ("SIFT", "PolyPhen", "DOMAINS", "miRNA")


@lru_cache(maxsize=256)
def _prediction_matrix(encoded):
    data = b64decode(encoded)
    if data.startswith(b"\x1f\x8b"):
        data = decompress(data)
    if not data.startswith(b"VEP") or (len(data) - 3) % (2 * len(_AMINO_ACIDS)):
        raise ValueError("Invalid Ensembl protein prediction matrix")
    return data


def _predict(encoded, position: int, amino_acid: str, classes):
    if not encoded or amino_acid not in _AMINO_ACIDS:
        return "-"
    matrix = _prediction_matrix(encoded)
    offset = 3 + 2 * ((position - 1) * len(_AMINO_ACIDS) + _AMINO_ACIDS.index(amino_acid))
    if not 3 <= offset < len(matrix):
        return "-"
    code, = unpack_from("<H", matrix, offset)
    if code == 0xFFFF:
        return "-"
    category = classes[code >> 14]
    score = (code & 0x3FF) / 1000
    return f"{category}({score:g})"


def protein_fields(annotation, metadata):
    result = {key: "-" for key in PROTEIN_COLUMNS}
    position = re.fullmatch(r"(\d+)(?:-(\d+))?", annotation.get("Protein_position", ""))
    if position:
        first, second = position.groups()
        start, stop = int(first), int(second or first)
        peptides = annotation.get("Amino_acids", "")
        ref, _, alt = peptides.partition("/")
        if second and ref == "-":
            start, stop = stop, start
        domains = [item.split(",", 2) for item in metadata.get("PROTEIN_DOMAINS", "").split(";") if item]
        result["DOMAINS"] = ",".join(label for left, right, label in domains
                                     if int(left) <= stop and int(right) >= start) or "-"
        if second is None and len(ref) == 1 and len(alt or ref) == 1 and ref.isupper():
            result["SIFT"] = _predict(metadata.get("SIFT_MATRIX"), start, alt or ref, _SIFT)
            result["PolyPhen"] = _predict(metadata.get("POLYPHEN_MATRIX"), start, alt or ref, _POLYPHEN)
    structure = metadata.get("NCRNA_STRUCTURE", "")
    cdna = re.fullmatch(r"(\d+)(?:-(\d+))?", annotation.get("cDNA_position", ""))
    if annotation.get("BIOTYPE") == "miRNA" and structure and cdna:
        coordinates = re.split(r"[\s:]+", structure.strip(), maxsplit=2)
        if len(coordinates) == 3 and all(value.isdigit() for value in coordinates[:2]):
            left, right = map(int, coordinates[:2])
            start, stop = (int(cdna[1]), int(cdna[2] or cdna[1]))
            symbols = "".join(symbol * int(count or 1) for symbol, count in
                              re.findall(r"([().])(\d*)", coordinates[2]))
            overlaps = set(symbols[max(start - left, 0):min(stop, right) - left + 1]) if stop >= left else set()
            terms = ["miRNA_loop" if symbol == "." else "miRNA_stem" for symbol in overlaps]
            result["miRNA"] = ",".join(sorted(terms)) or "-"
    return result
