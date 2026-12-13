"""Construct scored-input WT/MT FASTA from normalized pVACseq variant records."""

from collections import defaultdict
import csv
from pathlib import Path
import sys

import yaml

from .coding_sequence import translate


def combine_codons(changes):
    if not changes:
        raise ValueError("At least one codon change is required")
    result = list(changes[0].split("/", 1)[0].upper())
    changed = set()
    for change in changes:
        before, after = change.split("/")
        if len(before) != len(after) or len(before) != len(result):
            raise ValueError(f"Invalid codon change {change!r}")
        for offset, (reference, alternate) in enumerate(zip(before, after, strict=True)):
            if reference == alternate:
                continue
            if offset in changed:
                print("Warning: position has already been modified")
            result[offset] = alternate.upper()
            changed.add(offset)
    return translate("".join(result))


def before_stop(amino_acids: str) -> tuple[str, bool]:
    for marker in ("*", "X"):
        if marker in amino_acids:
            return amino_acids.partition(marker)[0], True
    return amino_acids, False


class PeptideFastaGenerator:
    def __init__(
        self, *, input_file, flanking_sequence_length, epitope_length, output_file, output_key_file,
        downstream_sequence_length=None, proximal_variants_file=None, trim_invalid_characters=False,
    ):
        self.input = Path(input_file)
        self.flank = flanking_sequence_length
        self.minimum_length = epitope_length
        self.fasta = Path(output_file)
        self.key = Path(output_key_file)
        self.downstream = downstream_sequence_length
        self.trim_invalid_characters = trim_invalid_characters
        self.nearby = defaultdict(lambda: defaultdict(list))
        if proximal_variants_file is not None:
            with Path(proximal_variants_file).open(newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    self.nearby[row["main_somatic_variant"]][row["protein_position"]].append(row)

    @staticmethod
    def distance_from_start(position, sequence):
        return position

    @staticmethod
    def distance_from_end(position, sequence):
        return len(sequence) - position - 1

    @staticmethod
    def trim_sequence(sequence):
        for marker in "*X?":
            while marker in sequence:
                left, _, right = sequence.partition(marker)
                sequence = right if len(left) <= len(right) else left
        return sequence

    def neighbors(self, variant, sequence, offset, *, germline_only):
        pieces = sequence
        for coordinate, records in self.nearby.get(variant, {}).items():
            included = [record for record in records if not germline_only or record["type"] == "germline"]
            if not included:
                continue
            wildtype, alternate = included[0]["amino_acid_change"].split("/")
            if len(included) > 1:
                alternate = combine_codons([record["codon_change"] for record in included])
            start = int(coordinate.partition("-")[0]) - 1 - offset
            end = start + len(alternate)
            low, high = max(start, 0), min(end, len(sequence))
            if low >= high or len(wildtype) != len(alternate):
                continue
            left, right = low - start, high - start
            if sequence[low:high] != wildtype[left:right]:
                raise ValueError(f"Variant {variant} has incompatible reference amino acids at {coordinate}")
            pieces = pieces[:low] + alternate[left:right] + pieces[high:]
        return pieces

    def frameshift(self, row, reference, position):
        altered = row["frameshift_amino_acid_sequence"]
        low = max(position - self.flank, 0)
        high = position + self.downstream if self.downstream else len(altered)
        prefix = altered[low:position]
        offset = position - len(prefix)
        variant = row["index"]
        wildtype = self.neighbors(variant, reference[low:position + self.flank], offset, germline_only=True)
        mutated_prefix = self.neighbors(variant, prefix, offset, germline_only=False)
        return wildtype, mutated_prefix + altered[low:high][len(prefix):]

    def substitution(self, row, reference, position, reference_change, alternate, stop):
        kind = row["variant_type"]
        variant = row["index"]
        source_length = 0 if reference_change == "-" else len(reference_change)
        window_length = min(2 * self.flank + (len(alternate) if kind == "inframe_ins" else source_length), len(reference))
        low = 0
        if self.distance_from_start(position, reference) >= self.flank:
            low = (len(reference) - window_length if self.distance_from_end(position, reference) < self.flank
                   else position - self.flank)
        sequence = reference[low:low + window_length]
        start = position - low
        end = start + source_length
        if reference_change != "-" and reference_change != sequence[start:end]:
            if row["amino_acid_change"].partition("/")[0].count("*") > 1:
                return None
            raise ValueError(
                f"Variant {variant} changes {reference_change!r}, but the reference sequence has {sequence[start:end]!r}"
            )

        same_position = self.nearby.get(variant, {}).get(row["protein_position"], [])
        if kind == "missense" and same_position:
            alternate = combine_codons([item["codon_change"] for item in same_position] + [row["codon_change"]])
        mutated = self.neighbors(variant, sequence, low, germline_only=False)
        wildtype = self.neighbors(variant, sequence, low, germline_only=True)
        suffix = "" if stop else mutated[end:]
        return wildtype, mutated[:start] + alternate + suffix

    def sequences(self, row):
        kind = row["variant_type"]
        reference = row["wildtype_amino_acid_sequence"]
        if kind not in {"FS", "missense", "inframe_ins", "inframe_del"}:
            return None
        position = int(row["protein_position"].partition("-")[0]) - 1
        if kind == "FS":
            return self.frameshift(row, reference, position) if 0 <= position < len(reference) else None
        ref, separator, alt = row["amino_acid_change"].partition("/")
        if not separator:
            return None
        ref = before_stop(ref)[0]
        alt, stop = before_stop(alt)
        if ref == "-" and kind != "inframe_del":
            position += 1
        if alt == "-" and kind == "inframe_del":
            alt = ""
        if 0 <= position < len(reference):
            return self.substitution(row, reference, position, ref, alt, stop)
        return None

    def execute(self):
        sequences = {}
        csv.field_size_limit(sys.maxsize)
        with self.input.open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                pair = self.sequences(row)
                if pair is None:
                    continue
                wildtype, mutant = pair
                if set(wildtype + mutant).intersection("*XU") or mutant in wildtype:
                    continue
                if min(len(wildtype), len(mutant)) < self.minimum_length:
                    continue
                sequences.setdefault(wildtype, []).append(f"WT.{row['index']}")
                sequences.setdefault(mutant, []).append(f"MT.{row['index']}")
        with self.fasta.open("w", newline="\n") as fasta, self.key.open("w", newline="\n") as key:
            for entry, (sequence, identifiers) in enumerate(sequences.items(), 1):
                fasta.write(f">{entry}\n{sequence}\n")
                yaml.safe_dump({entry: identifiers}, key, default_flow_style=False)
