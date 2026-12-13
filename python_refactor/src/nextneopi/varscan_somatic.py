"""Call paired somatic variants from a normal-first, tumor-second SAMtools mpileup."""

from dataclasses import dataclass
from functools import lru_cache
from gzip import open as gzip_open
from math import exp, log, log10
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from threading import Lock

from .varscan_probability import format_probability


_DNA = "ACGT"
_INDEL = re.compile(r"([+-])([0-9]+)")
_SUBSTITUTION = re.compile(r"[ACGTacgt]")
_LOG_FACTORIAL = [0.0]
_FACTORIAL_LOCK = Lock()
_VCF_HEADER = """##fileformat=VCFv4.2
##source=VarScan2
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth of quality bases">
##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Indicates if record is a somatic mutation">
##INFO=<ID=SS,Number=1,Type=Integer,Description="Somatic status of variant (0=Reference,1=Germline,2=Somatic,3=LOH, or 5=Unknown)">
##INFO=<ID=SSC,Number=1,Type=String,Description="Somatic score in Phred scale (0-255) derived from somatic p-value">
##INFO=<ID=GPV,Number=1,Type=Float,Description="Fisher's Exact Test P-value of tumor+normal versus no variant for Germline calls">
##INFO=<ID=SPV,Number=1,Type=Float,Description="Fisher's Exact Test P-value of tumor versus normal for Somatic/LOH calls">
##FILTER=<ID=str10,Description="Less than 10% or more than 90% of variant supporting reads on one strand">
##FILTER=<ID=indelError,Description="Likely artifact due to indel reads at this position">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
##FORMAT=<ID=RD,Number=1,Type=Integer,Description="Depth of reference-supporting bases (reads1)">
##FORMAT=<ID=AD,Number=1,Type=Integer,Description="Depth of variant-supporting bases (reads2)">
##FORMAT=<ID=FREQ,Number=1,Type=String,Description="Variant allele frequency">
##FORMAT=<ID=DP4,Number=1,Type=String,Description="Strand read counts: ref/fwd, ref/rev, var/fwd, var/rev">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR
"""


@dataclass(frozen=True)
class SomaticParameters:
    normal_coverage: int = 10
    tumor_coverage: int = 10
    minimum_reads: int = 2
    quality: int = 15
    frequency: float = 0.20
    homozygous_frequency: float = 0.75
    tumor_purity: float = 0.95
    normal_purity: float = 1.0
    germline_threshold: float = 0.99
    somatic_threshold: float = 0.05
    filter_strand: bool = True


@dataclass
class Support:
    forward: int = 0
    reverse: int = 0
    quality_sum: int = 0

    @property
    def count(self) -> int:
        return self.forward + self.reverse

    def add(self, forward: bool, quality: int) -> None:
        if forward:
            self.forward += 1
        else:
            self.reverse += 1
        self.quality_sum += quality


@dataclass(frozen=True)
class Consensus:
    allele: str
    copies: int
    reference: Support
    alternate: Support


def count_alleles(reference: str, pileup: str, qualities: str, minimum: int) -> dict[str, Support]:
    """Decode read boundaries, strands, and length-prefixed insertion/deletion alleles."""
    ref_reads = Support()
    counts: dict[str, Support] = {}
    offset = quality_offset = quality = 0
    while offset < len(pileup):
        token = pileup[offset]
        offset += 1
        if quality_offset < len(qualities):
            quality = ord(qualities[quality_offset]) - 33
        if token == "^":
            offset += 1
            continue
        if token == "$":
            continue
        if token in ".,":
            if offset < len(pileup) and pileup[offset] in "+-":
                # The indel takes the quality of its anchor when the anchor matches the reference.
                continue
            if quality >= minimum:
                ref_reads.add(token == ".", quality)
        elif token in "+-":
            descriptor = _INDEL.match(pileup, offset - 1)
            if descriptor is None:
                raise ValueError("Missing length after pileup indel marker")
            stop = descriptor.end() + int(descriptor[2])
            if stop > len(pileup):
                raise ValueError("Truncated pileup indel sequence")
            bases = pileup[descriptor.end():stop]
            offset = stop
            sequence = "".join(base for base in bases if base.upper() in "ACGTN")
            if not sequence:
                continue
            counts.setdefault(token + sequence.upper(), Support()).add(sequence == sequence.upper(), quality)
            if quality_offset == len(qualities):
                continue
        elif token.upper() in _DNA and quality >= minimum:
            counts.setdefault(token.upper(), Support()).add(token.isupper(), quality)
        quality_offset += 1
    counts.setdefault(reference, ref_reads)
    return counts


def call_sample(reference: str, counts: dict[str, Support], frequency: float, settings: SomaticParameters) -> Consensus | None:
    ref = counts[reference]
    total = sum(value.count for value in counts.values())
    best, alt = "", Support()
    for allele in sorted(counts):
        value = counts[allele]
        if allele != reference and value.count > alt.count and value.quality_sum >= settings.quality * value.count:
            best, alt = allele, value
    if alt.count >= settings.minimum_reads and alt.count / total >= frequency:
        if reference == "N" and len(best) == 1 and alt.count / total < settings.homozygous_frequency:
            return None
        copies = 2 if alt.count / total >= settings.homozygous_frequency else 1
        return Consensus(best, copies, ref, alt)
    if ref.count > settings.minimum_reads and reference != "N":
        return Consensus(reference, 0, ref, alt)
    return None


@lru_cache(maxsize=32768)
def exact_probability(a: int, b: int, c: int, d: int) -> float:
    """Follow VarScan's right-tail test and its left-tail fallback near 1."""
    total = a + b + c + d
    fact = _LOG_FACTORIAL
    if total >= len(fact):
        with _FACTORIAL_LOCK:
            for index in range(len(fact), total + 1):
                fact.append(fact[-1] + log(index))
    margins = fact[a + b] + fact[c + d] + fact[a + c] + fact[b + d]

    def tail(indices) -> float:
        value = 0.0
        for step in indices:
            value += exp(margins - (fact[a + step] + fact[b - step] + fact[c - step] + fact[d + step] + fact[total]))
        return value

    right = tail(range(min(b, c) + 1))
    return tail(range(0, -min(a, d) - 1, -1)) if right >= 0.999 else right


def frequency(ref: int, alt: int) -> float:
    return alt / (ref + alt) if ref + alt else float("nan")


def decision(normal: Consensus, tumor: Consensus, normal_alt: int, settings: SomaticParameters):
    n_ref, t_ref, t_alt = normal.reference.count, tumor.reference.count, tumor.alternate.count
    is_same = normal.allele == tumor.allele and normal.copies == tumor.copies
    alleles_match = tumor.copies > 0 or normal.allele == tumor.allele
    if is_same and not normal.copies:
        return None
    comparison = exact_probability(n_ref, normal_alt, t_ref, t_alt)
    n_freq, t_freq = frequency(n_ref, normal_alt), frequency(t_ref, t_alt)
    total_ref, total_alt = n_ref + t_ref, normal_alt + t_alt
    germline_probability = 1.0
    chosen = tumor.allele if tumor.copies else normal.allele

    if is_same and comparison > settings.somatic_threshold:
        germline_probability = exact_probability(total_ref + total_alt, 0, total_ref, total_alt)
        if germline_probability > settings.somatic_threshold:
            return None
        status = 1
    elif (len(normal.allele) > 1) != (len(tumor.allele) > 1) and normal.copies and tumor.copies:
        status = 5
        return chosen, status, "indelError", germline_probability, comparison, normal.copies
    elif comparison <= settings.somatic_threshold or n_freq == 0.0:
        if normal.copies == 0 and (tumor.copies == 2 or (tumor.copies == 1 and t_freq > n_freq)):
            status = 2
        elif normal.copies == 1 and tumor.copies in (0, 2):
            status = 3
        elif alleles_match:
            if n_freq > settings.frequency:
                status = 1
            elif t_freq - n_freq >= 0.30:
                status = 2
            elif n_freq - t_freq >= 0.30:
                status = 3
            else:
                status = 1
                germline_probability = exact_probability(total_ref + total_alt, 0, total_ref, total_alt)
        elif normal.copies == tumor.copies == 1 and t_freq > n_freq:
            return chosen, 2, "PASS", germline_probability, comparison, 0
        else:
            status = 5
    elif alleles_match:
        germline_probability = exact_probability(total_ref + total_alt, 0, total_ref, total_alt)
        if germline_probability > settings.germline_threshold:
            return None
        status = 1
    elif not normal.copies or not tumor.copies:
        return None
    else:
        status, chosen = 5, f"{normal.allele}/{tumor.allele}"
    return chosen, status, "PASS", germline_probability, comparison, normal.copies


def encode_alleles(ref: str, allele: str) -> tuple[str, str]:
    alleles = allele.split("/")
    longest_deletion = max((value[1:] for value in alleles if value.startswith("-")), key=len, default="")
    encoded = []
    for value in alleles:
        if value.startswith("-"):
            encoded.append(ref + longest_deletion.replace(value[1:], "", 1) if len(value) - 1 < len(longest_deletion) else ref)
        elif value.startswith("+"):
            encoded.append(ref + value[1:] + longest_deletion)
        else:
            encoded.append(value + longest_deletion)
    return ref + longest_deletion, ",".join(encoded)


def format_sample(call: Consensus, depth: int, alternate: int, copies: int, index: int = 1) -> str:
    gt = ("0/0", f"0/{index}", f"{index}/{index}")[copies]
    freq = frequency(call.reference.count, alternate) * 100
    percent = f"{freq:.2f}".rstrip("0").rstrip(".") if freq == freq else "NaN"
    dp4 = f"{call.reference.forward},{call.reference.reverse},{call.alternate.forward},{call.alternate.reverse}"
    return f"{gt}:.:{depth}:{call.reference.count}:{alternate}:{percent}%:{dp4}"


def _can_support_alternate(pileup: str, minimum: int) -> bool:
    # Keep the full parser for indels. For SNVs, counting raw base symbols
    # also counts low-quality bases and some read-start markers, so it can
    # overestimate support but cannot discard a callable alternate allele.
    if "+" in pileup or "-" in pileup:
        return True
    start = 0
    for _ in range(minimum):
        match = _SUBSTITUTION.search(pileup, start)
        if match is None:
            return False
        start = match.end()
    return True


def call_site(fields: list[str], settings: SomaticParameters) -> tuple[str, str] | None:
    chrom, position, reference, normal_depth, normal_pileup, normal_q, tumor_depth, tumor_pileup, tumor_q = fields[:9]
    n_depth, t_depth = int(normal_depth), int(tumor_depth)
    if n_depth < settings.normal_coverage or t_depth < settings.tumor_coverage:
        return None
    minimum = settings.minimum_reads
    if minimum > 0 and not (_can_support_alternate(tumor_pileup, minimum)
                            or _can_support_alternate(normal_pileup, minimum)):
        return None
    reference = reference.upper()
    tumor = call_sample(reference, count_alleles(reference, tumor_pileup, tumor_q, settings.quality),
                        settings.frequency * settings.tumor_purity, settings)
    if tumor is None:
        return None
    normal_counts = count_alleles(reference, normal_pileup, normal_q, settings.quality)
    if tumor.copies:
        normal_counts = {key: value for key, value in normal_counts.items() if key in (reference, tumor.allele)}
    normal = call_sample(reference, normal_counts, settings.frequency / settings.normal_purity, settings)
    if normal is None:
        return None
    n_alt = normal_counts.get(tumor.allele, Support()).count if tumor.copies else normal.alternate.count
    result = decision(normal, tumor, n_alt, settings)
    if result is None:
        return None
    allele, status, label, germline, somatic, n_copies = result
    ref_forward = tumor.reference.forward / tumor.reference.count if tumor.reference.count else 0.5
    alt_forward = tumor.alternate.forward / tumor.alternate.count if tumor.alternate.count else 0.5
    if (settings.filter_strand and tumor.reference.count and abs(ref_forward - alt_forward) > 0.10
            and (alt_forward < 0.10 or alt_forward > 0.90)):
        return None

    ref, alt = encode_alleles(reference, allele)
    score = min(255, int(-10 * log10(somatic))) if somatic > 0 and status in (1, 2, 3) else (255 if status in (2, 3) else 0)
    flag = ";SOMATIC" if status == 2 else ""
    info = f"DP={n_depth + t_depth}{flag};SS={status};SSC={score};GPV={format_probability(germline)};SPV={format_probability(somatic)}"
    sample_fields = "GT:GQ:DP:RD:AD:FREQ:DP4"
    normal_field = format_sample(normal, n_depth, n_alt, n_copies)
    tumor_field = format_sample(tumor, t_depth, tumor.alternate.count, tumor.copies, 2 if "," in alt else 1)
    line = "\t".join((chrom, position, ".", ref, alt, ".", label, info, sample_fields, normal_field, tumor_field)) + "\n"
    kind = "indel" if "+" in allele or "-" in allele else "snp"
    return kind, line


def call_somatic(pileup: Path, prefix: Path, settings: SomaticParameters = SomaticParameters()) -> tuple[Path, Path]:
    """Publish separate SNP and indel VCFs for the mainline paired-mpileup mode."""
    opener = gzip_open if pileup.suffix == ".gz" else open
    with opener(pileup, "rt") as source:
        fields = ((number, row.rstrip("\r\n").split("\t")) for number, row in enumerate(source, 1) if row.strip())
        return _call_somatic_fields(fields, prefix, settings, str(pileup))


def call_somatic_pileup(rows, prefix: Path, settings: SomaticParameters = SomaticParameters()) -> tuple[Path, Path]:
    """Consume native pileup columns without serializing an intermediate file."""
    return _call_somatic_fields(enumerate(rows, 1), prefix, settings, "native pileup")


def _call_somatic_fields(rows, prefix, settings, source_name):
    files = tuple(prefix.with_name(f"{prefix.name}.{kind}.vcf") for kind in ("snp", "indel"))
    with TemporaryDirectory(prefix=".varscan-", dir=prefix.parent) as directory:
        staged = tuple(Path(directory) / file.name for file in files)
        with staged[0].open("w") as snps, staged[1].open("w") as indels:
            for stream in (snps, indels):
                stream.write(_VCF_HEADER)
            for number, fields in rows:
                try:
                    call = call_site(fields, settings)
                except (IndexError, ValueError) as error:
                    raise ValueError(f"{source_name}:{number}: invalid paired mpileup row") from error
                if call is not None:
                    kind, record = call
                    (snps if kind == "snp" else indels).write(record)
        for result, destination in zip(staged, files, strict=True):
            result.replace(destination)
    return files
