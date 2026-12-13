"""Look up the full-length exact peptide matches retained by the protein report."""

from array import array
from collections import Counter, deque
from pathlib import Path
from shlex import split

from pysam import FastxFile


LETTERS = {letter: index for index, letter in enumerate(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ*")}
ENCODING = bytes(LETTERS.get(byte, 31) for byte in range(256))


def _reference_files(database: Path) -> list[Path]:
    alias = database if database.suffix == ".pal" else database.with_name(database.name + ".pal")
    if alias.is_file():
        db_names = []
        with alias.open(encoding="utf-8") as stream:
            for line in stream:
                fields = split(line, comments=True)
                if not fields:
                    continue
                if fields[0] == "DBLIST":
                    db_names.extend(fields[1:])
                if fields[0] in {"OIDLIST", "SEQIDLIST", "TAXIDLIST", "GILIST"}:
                    raise ValueError(f"Reference protein aliases with {fields[0]} require a FASTA export")
        if not db_names:
            raise ValueError(f"No FASTA sources listed in {alias}")
        files = [alias.parent / name for name in db_names]
    else:
        files = [database]
    for path in files:
        if not path.is_file():
            raise ValueError(f"Missing reference protein FASTA {path}")
    return files


def _automaton(peptides: list[str]) -> tuple[array, list[list[int]]]:
    goto = [{}]
    matched = [[]]
    for index, peptide in enumerate(peptides):
        state = 0
        letters = peptide.encode("ascii").translate(ENCODING)
        if 31 in letters:
            continue
        for letter in letters:
            child = goto[state].get(letter)
            if child is None:
                child = len(goto)
                goto[state][letter] = child
                goto.append({})
                matched.append([])
            state = child
        matched[state].append(index)

    transitions = array("I", [0]) * (32 * len(goto))
    fail = [0] * len(goto)
    todo = deque([0])
    while todo:
        state = todo.popleft()
        offset = state * 32
        if state:
            fallback = fail[state]
            source = fallback * 32
            transitions[offset:offset + 32] = transitions[source:source + 32]
            matched[state].extend(matched[fallback])
        for letter, child in goto[state].items():
            if state:
                fail[child] = transitions[fail[state] * 32 + letter]
            transitions[offset + letter] = child
            todo.append(child)
    return transitions, matched


def _search(peptides: list[str], sequences: list[Path], limit: int) -> list[deque]:
    transitions, matched = _automaton(peptides)
    hits = [deque(maxlen=limit) for _ in peptides]
    for file in sequences:
        with FastxFile(str(file)) as proteins:
            for protein in proteins:
                state = 0
                positions = Counter()
                for letter in protein.sequence.upper().encode("ascii").translate(ENCODING):
                    state = transitions[state * 32 + letter]
                    for match in matched[state]:
                        positions[match] += 1
                for match, count in positions.items():
                    # Identical full-length alignments have equal scores. BLAST breaks these ties by descending OID.
                    hits[match].appendleft((protein.name, count))
    return hits


def write_reference_hits(database: Path, reports: list[tuple[Path, Path]], limit: int = 5) -> None:
    """Scan the reference FASTAs once and write exact-hit tables for each query batch."""
    batches = []
    peptides = {}
    for queries, output in reports:
        with FastxFile(str(queries)) as records:
            batch = []
            for record in records:
                sequence = record.sequence.upper()
                if not sequence:
                    raise ValueError(f"Empty query peptide {record.name} in {queries}")
                batch.append((record.name, sequence))
                peptides.setdefault(sequence, len(peptides))
        batches.append((batch, output))
    hits = _search(list(peptides), _reference_files(database), limit) if peptides else []
    for batch, output in batches:
        with output.open("w", encoding="utf-8") as stream:
            for query_name, peptide in batch:
                length = len(peptide)
                for subject, appearances in hits[peptides[peptide]]:
                    row = f"{query_name}\t{subject}\t{length}\t{length}\t{length}\t{peptide}\n"
                    stream.write(row * appearances)
