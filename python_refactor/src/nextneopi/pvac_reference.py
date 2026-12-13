"""Compare aggregated pVAC candidates with the configured reference proteome."""

from collections import defaultdict
import csv
from dataclasses import dataclass
from itertools import groupby
import json
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory
from time import sleep

from pysam import FastxFile

from .protein_search import ENCODING, _automaton


WINDOW = 8
ORGANISMS = {"human": "Homo sapiens", "mouse": "Mus musculus", "dog": "Canis lupus familiaris", "cow": "Bos taurus",
             "pig": "Sus scrofa", "horse": "Equus caballus", "sheep": "Ovis aries", "chimpanzee": "Pan troglodytes",
             "rhesus macaque": "Macaca mulatta", "gorilla": "Gorilla gorilla", "bonobo": "Pan paniscus"}
PROTEIN_FIELDS = ("Peptide", "Hit ID", "Hit Definition", "Match Window", "Match Sequence", "Match Start", "Match Stop")


@dataclass(frozen=True)
class Query:
    candidate: dict
    window: str | None
    mutant: str
    wildtype: str


@dataclass(frozen=True)
class Hit:
    identifier: str
    definition: str
    sequence: str
    start: int
    end: int

    def report(self):
        return dict(zip(PROTEIN_FIELDS[1:],
                        (self.identifier, self.definition, self.sequence[self.start:self.end], self.sequence,
                         self.start + 1, self.end + 1), strict=True))


def _novel_window(wildtype, mutant, epitope, frameshift):
    first = next((i for i, (wt, mt) in enumerate(zip(wildtype, mutant)) if wt != mt), min(len(wildtype), len(mutant)))
    if wildtype == mutant:
        return None
    if frameshift:
        position = mutant.find(epitope)
        if position < 0:
            return None
        start = max(0, first - WINDOW + 1, position - WINDOW + 1)
        return mutant[start:start + len(epitope) + 2 * (WINDOW - 1)]
    suffix = next((i for i, (wt, mt) in enumerate(zip(reversed(wildtype), reversed(mutant))) if wt != mt),
                  min(len(wildtype), len(mutant)))
    start = max(0, first - WINDOW + 1)
    stop = min(len(mutant), len(mutant) - min(suffix, len(mutant) - first) + WINDOW - 1)
    return mutant[start:stop]


def _queries(rows, fasta, splice):
    sequences = {}
    with FastxFile(str(fasta)) as stream:
        for record in stream:
            tag, _, name = record.name.partition(".")
            sequences[name, tag] = record.sequence
    mutant_tag = "ALT" if splice else "MT"
    for row in rows:
        identifier = row["ID"] if splice else row["Index"]
        wildtype, mutant = (sequences.get((identifier, tag), "") for tag in ("WT", mutant_tag))
        window = None
        if mutant and wildtype:
            frameshift = not splice and identifier.rsplit(".", 2)[-2] == "FS"
            window = _novel_window(wildtype, mutant, row["Best Peptide"], frameshift)
        yield Query(row, window, mutant, "" if splice else wildtype)


def _windows(sequence):
    return {sequence[i:i + WINDOW] for i in range(len(sequence) - WINDOW + 1)}


def _merge_hits(hits):
    combined = []
    key = lambda hit: (hit.identifier, hit.definition, hit.sequence)
    for identity, values in groupby(sorted(set(hits), key=lambda hit: (*key(hit), hit.start)), key=key):
        start, end = None, None
        for hit in values:
            # The reference report merges adjacent start positions of overlapping windows.
            if start is not None and hit.start > end - WINDOW + 1:
                combined.append(Hit(*identity, start, end))
                start = None
            if start is None:
                start = hit.start
            end = hit.end
        if start is not None:
            combined.append(Hit(*identity, start, end))
    return sorted(combined, key=lambda hit: (hit.end - hit.start, hit.identifier, hit.start), reverse=True)


def _exact_reference(queries, reference, splice):
    by_motif = defaultdict(list)
    for index, query in enumerate(queries):
        if query.window:
            for motif in _windows(query.window) - _windows(query.wildtype):
                by_motif[motif].append(index)
    results = defaultdict(list)
    if not by_motif:
        return results
    motifs = list(by_motif)
    transitions, matches = _automaton(motifs)
    with FastxFile(str(reference)) as proteins:
        for protein in proteins:
            sequence = protein.sequence.upper()
            definition = f"{protein.name} {protein.comment}" if protein.comment else protein.name
            state = 0
            first_hits = {}
            for end, code in enumerate(sequence.encode("ascii").translate(ENCODING), 1):
                state = transitions[state * 32 + code]
                for match in matches[state]:
                    first_hits.setdefault(match, end)
            for match, end in first_hits.items():
                hit = Hit(protein.name, definition, sequence, end - WINDOW, end)
                for index in by_motif[motifs[match]]:
                    transcript = queries[index].candidate.get("Best Transcript")
                    if splice or not transcript or transcript not in definition:
                        results[index].append(hit)
    return results


def _blast_records(sequence, blastp, database, organism, work):
    from Bio.Blast import NCBIWWW, NCBIXML

    word = min(WINDOW, 7, len(sequence) // 2)
    if blastp:
        with TemporaryDirectory(dir=work) as directory:
            fasta, xml = (Path(directory) / name for name in ("query.fa", "hits.xml"))
            fasta.write_text(f">query\n{sequence}\n", encoding="utf-8")
            with xml.open("w", encoding="utf-8") as output:
                run([blastp, "-query", str(fasta), "-db", database, "-outfmt", "5", "-word_size", str(word),
                     "-gapopen", "32767", "-gapextend", "32767"], stdout=output, check=True)
            with xml.open(encoding="utf-8") as source:
                return list(NCBIXML.parse(source))
    sleep(10)
    with NCBIWWW.qblast("blastp", database, sequence, entrez_query=f"{organism} [Organism]", word_size=word,
                        gapcosts="32767 32767", hitlist_size=500) as reply:
        return list(NCBIXML.parse(reply))


def _blast_reference(queries, blastp, database, organism, work):
    by_sequence = defaultdict(list)
    for index, query in enumerate(queries):
        if query.window and len(query.window) >= WINDOW:
            by_sequence[query.mutant].append(index)
    results = defaultdict(list)
    for sequence, indices in by_sequence.items():
        for record in _blast_records(sequence, blastp, database, organism, work):
            for alignment in record.alignments:
                if organism and not alignment.title.endswith(f" [{organism}]"):
                    continue
                for segment in alignment.hsps:
                    for match in re.split(r"[+ ]", segment.match):
                        for motif in _windows(match):
                            start = match.index(motif)
                            hit = Hit(alignment.hit_id, alignment.hit_def, match, start, start + WINDOW)
                            for index in indices:
                                query = queries[index]
                                if motif in query.window and motif not in query.wildtype:
                                    results[index].append(hit)
    return results


def _metric_matches(hits):
    result = []
    for window, group in groupby(hits, key=lambda hit: hit["Match Window"]):
        matches = list(group)
        definitions = [hit["Hit Definition"] for hit in matches]
        genes = sorted({m[1] for text in definitions if (m := re.search(r"gene_symbol:([A-Z0-9]+)", text))})
        row = {"Matched Peptide": window, "Hit IDs": [hit["Hit ID"] for hit in matches]}
        if genes:
            transcripts = sorted({m[1] for text in definitions if (m := re.search(r"transcript:(ENS[A-Z0-9.]+)", text))})
            row.update(Genes=", ".join(genes), Transcripts=", ".join(transcripts))
        else:
            row["Hit Definitions"] = definitions
        result.append(row)
    return result


def annotate_reference_matches(source, fasta, metrics, *, species, splice, reference, blastp, database, work):
    with source.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = list(reader.fieldnames or ())
        queries = list(_queries(reader, fasta, splice))
    if reference:
        hits = _exact_reference(queries, reference, splice)
    else:
        organism = ORGANISMS.get(species)
        if organism is None and not blastp:
            raise ValueError(f"No remote BLAST organism is defined for {species!r}. Supply a reference FASTA or local BLAST.")
        hits = _blast_reference(queries, blastp, database, organism, work)
    if "Ref Match" not in fields:
        fields.insert(max(0, len(fields) - 1), "Ref Match")
    epitope = "Epitope Seq" if splice else "MT Epitope Seq"
    evidence_fields = ("ID",) if splice else ("Chromosome", "Start", "Stop", "Reference", "Variant", "Transcript")
    metrics_data = json.loads(metrics.read_text(encoding="utf-8")) if metrics is not None else None
    report, evidence = work / "reference-summary.tsv", work / "reference-hits.tsv"
    with (report.open("w", newline="", encoding="utf-8") as table,
          evidence.open("w", newline="", encoding="utf-8") as details):
        writer = csv.DictWriter(table, fields, delimiter="\t")
        writer.writeheader()
        details_writer = csv.DictWriter(details, (*evidence_fields, epitope, *PROTEIN_FIELDS), delimiter="\t", extrasaction="ignore")
        details_writer.writeheader()
        for index, query in enumerate(queries):
            row = query.candidate
            matches = [hit.report() for hit in _merge_hits(hits.get(index, ()))]
            row["Ref Match"] = bool(matches) if query.window is not None else "Not Run"
            writer.writerow(row)
            if matches:
                counts = {**row, epitope: row["Best Peptide"], "Peptide": query.window}
                if not splice:
                    counts.update(zip(evidence_fields[:5], row["ID"].rsplit("-", 4)))
                    if reference:
                        counts["Transcript"] = row["Best Transcript"]
                details_writer.writerows({**counts, **hit} for hit in matches)
            if metrics_data is not None and row["ID"] in metrics_data:
                metrics_data[row["ID"]]["reference_matches"] = {
                    "count": len(matches), "query_peptide": query.window, "matches": _metric_matches(matches),
                }
    report.replace(source)
    evidence.replace(Path(f"{source}.reference_matches"))
    if metrics_data is not None:
        pending = work / "reference-metrics.json"
        pending.write_text(json.dumps(metrics_data, indent=2), encoding="utf-8")
        pending.replace(metrics)
