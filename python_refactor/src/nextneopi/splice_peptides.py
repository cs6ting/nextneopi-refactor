"""Reconstruct alternative coding transcripts and enumerate their unique peptides."""

from collections import defaultdict
from pathlib import Path

from .coding_sequence import COMPLEMENT, translate


def coding_intervals(cds, junction, anchor: str, strand: int):
    """Map one-based, inclusive coding exon intervals to the alternative junction."""
    read_start, read_stop = junction
    reverse = anchor == "NDA" or (anchor == "A" and strand == 1) or (anchor == "D" and strand == -1)
    if anchor not in {"NDA", "A", "D"} or strand not in {-1, 1}:
        raise ValueError(f"Invalid splice junction anchor or strand: {anchor!r}, {strand}")
    if reverse:
        known, new = read_stop, read_start
        column = 0
    else:
        known, new = read_start, read_stop
        column = 1
    index = next((i for i, interval in enumerate(cds) if interval[column] == known), None)
    if index is None:
        return None
    if anchor == "NDA":
        prior = next((i for i, interval in enumerate(cds) if interval[1] == new), None)
        return (*cds[:prior + 1], *cds[index:]) if prior is not None and prior < index else None
    # Find the coding interval whose opposite boundary is moved to the novel site.
    if reverse:
        for i in range(index - 1, -1, -1):
            if cds[i][0] < new < cds[i + 1][0]:
                return (*cds[:i], (cds[i][0], new), *cds[i + 1:])
    else:
        for i in range(index + 1, len(cds)):
            if cds[i - 1][1] < new < cds[i][1]:
                return (*cds[:i], (new, cds[i][1]), *cds[i + 1:])
    return None


def _personal_cds(fasta, vcf, sample: str, chrom: str, intervals, strand: int) -> tuple[str, str]:
    pieces = []
    for first, last in intervals:
        bases = list(fasta.fetch(chrom, first - 1, last))
        if chrom in vcf.header.contigs:
            for record in vcf.fetch(chrom, first - 1, last):
                if not first <= record.pos <= last or len(record.ref) != 1 or not record.alts:
                    continue
                if any(alt not in "ACGTN" or len(alt) != 1 for alt in record.alts):
                    continue
                genotype = record.samples[sample].get("GT") or ()
                called = {allele for allele in genotype if allele is not None}
                if called and called != {0}:
                    bases[record.pos - first] = record.alts[0]
        pieces.append("".join(bases))
    dna = "".join(pieces).upper()
    if strand == -1:
        dna = dna.translate(COMPLEMENT)[::-1]
    extra = (-len(dna)) % 3
    protein = translate(dna + "N" * extra, to_stop=True)
    return protein if protein.startswith("M") else "", "yes" if extra else "no"


class JunctionPeptides:
    """Supply model-ready transcript sequences at the pVACsplice 5.3.0 entry."""

    def __init__(self, **kwargs):
        self.fasta_path = Path(kwargs["fasta_path"])
        self.variants_path = Path(kwargs["vcf"])
        self.sample = kwargs["sample_name"]
        self.chrom = str(kwargs["chrom"])
        self.junction = tuple(map(int, kwargs["junction_coors"]))
        self.anchor, self.strand = kwargs["anchor"], int(kwargs["strand"])
        self.index = kwargs["fasta_index"]
        self.output = Path(kwargs["output_file"])
        transcript = kwargs["tscript_id"]
        gtf = kwargs["gtf_df"]
        self.wildtype = gtf.loc[(gtf["transcript_id"] == transcript) & (gtf["feature"] == "CDS"),
                                ["cds_chrom", "cds_start", "cds_stop"]].sort_values("cds_start").reset_index(drop=True)
        self.alternative = None

    def create_wt_df(self):
        cds = tuple((int(first), int(last)) for first, last in zip(self.wildtype.cds_start, self.wildtype.cds_stop, strict=True))
        self.alternative = coding_intervals(cds, self.junction, self.anchor, self.strand)
        return self.wildtype if self.alternative else self.wildtype.iloc[:0]

    def create_alt_df(self):
        import pandas as pd

        return pd.DataFrame([(self.chrom, start, stop) for start, stop in self.alternative or ()],
                            columns=self.wildtype.columns)

    def get_aa_sequence(self, table):
        from pysam import FastaFile, VariantFile

        with FastaFile(str(self.fasta_path)) as fasta, VariantFile(str(self.variants_path)) as vcf:
            if self.sample not in vcf.header.samples:
                raise ValueError(f"Missing splice sample {self.sample!r} in {self.variants_path}")
            intervals = zip(map(int, table.cds_start), map(int, table.cds_stop), strict=True)
            return _personal_cds(fasta, vcf, self.sample, self.chrom, intervals, self.strand)

    def create_sequence_fasta(self, wt: str, alternate: str) -> None:
        content = f">WT.{self.index}\n{wt}\n>ALT.{self.index}\n{alternate}\n"
        with self.output.open("a+", encoding="utf-8") as target:
            target.seek(0)
            if content not in target.read():
                target.write(content)


def _kmers(sequence: str, lengths: tuple[int, ...]) -> dict[str, int]:
    peptides = {}
    for i in range(len(sequence)):
        for size in lengths:
            peptide = sequence[i:i + size]
            if len(peptide) == size and "X" not in peptide:
                peptides[peptide] = i + 1
    return peptides


def write_splice_kmers(transcripts: Path, output: Path, sample: str, lengths: tuple[int, ...]) -> dict[int, Path]:
    from pysam import FastxFile

    lengths = tuple(dict.fromkeys(lengths))
    if not lengths or any(size <= 0 for size in lengths):
        raise ValueError("Splice peptide lengths must be positive")
    counterparts = defaultdict(dict)
    with FastxFile(str(transcripts)) as fasta:
        for record in fasta:
            kind, _, name = record.name.partition(".")
            if kind not in ("WT", "ALT") or not name or kind in counterparts[name]:
                raise ValueError(f"Invalid or duplicate splice FASTA identifier {record.name}")
            counterparts[name][kind] = record.sequence
    sequences = defaultdict(list)
    for name, pair in sorted(counterparts.items()):
        if pair.keys() != {"WT", "ALT"}:
            raise ValueError(f"Incomplete splice FASTA pair for {name}")
        wildtype, alternate = (_kmers(pair[kind], lengths) for kind in ("WT", "ALT"))
        for peptide, pos in alternate.items():
            if peptide not in wildtype:
                sequences[peptide].append(f"{name};{pos}")
    rows = defaultdict(list)
    for peptide, keys in sequences.items():
        identifier = ",".join(sorted(keys)).replace(";", ".")
        rows[len(peptide)].append((identifier, peptide))
    output.mkdir(parents=True, exist_ok=True)
    files = {}
    for size, peptides in rows.items():
        path = output / f"{sample}.{size}.fa"
        with path.open("w", encoding="utf-8") as stream:
            for identifier, peptide in sorted(peptides):
                stream.write(f">{identifier}\n{peptide}\n")
        files[size] = path
    return files


class SpliceKmers:
    def __init__(self, **kwargs):
        self.fasta = Path(kwargs["fasta"])
        self.output = Path(kwargs["output_dir"])
        self.sample = kwargs["sample_name"]
        first = kwargs["class_i_epitope_length"] if kwargs["class_i_hla"] else ()
        second = kwargs["class_ii_epitope_length"] if kwargs["class_ii_hla"] else ()
        self.lengths = (*first, *second)

    def execute(self):
        write_splice_kmers(self.fasta, self.output, self.sample, self.lengths)
