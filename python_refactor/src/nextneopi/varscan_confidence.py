"""Classify VarScan VCF records by status and confidence."""

from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory


_STATUS = {"1": "Germline", "2": "Somatic", "3": "LOH"}


def allele_fraction(keys: list[str], sample: str) -> float | None:
    fields = dict(zip(keys, sample.split(":")))
    ref, alt = int(fields.get("RD", "0")), int(fields.get("AD", "0"))
    if "DP4" in fields:
        ref_forward, ref_reverse, alt_forward, alt_reverse = map(int, fields["DP4"].split(","))
        if ref_forward or ref_reverse or alt_forward or alt_reverse:
            ref, alt = ref_forward + ref_reverse, alt_forward + alt_reverse
    return alt / (ref + alt) if ref + alt else None


def classify(
    row: str, min_tumor_freq: float, max_normal_freq: float, p_value: float, *, gatk_gathered: bool = False,
) -> tuple[str, bool] | None:
    fields = row.rstrip("\n").split("\t")
    # VCF INFO fields are unordered. Resolve status before choosing the
    # corresponding probability, preferring SPV to the generic PV fallback.
    info = dict(entry.split("=", 1) for entry in fields[7].split(";") if "=" in entry)
    kind = _STATUS.get(info.get("SS"))
    if kind is None:
        return None
    # GATK GatherVcfs alphabetizes INFO before VarScan 2.4.6 processSomatic.
    # In that stream GPV precedes SS, so the upstream parser has not yet
    # seen the germline status and uses SPV. Standalone VCFs retain GPV.
    use_gpv = kind == "Germline" and not gatk_gathered
    probability = float(info.get("GPV", "1") if use_gpv else info.get("SPV", info.get("PV", "1")))
    keys = fields[8].split(":")
    normal, tumor = (allele_fraction(keys, sample) for sample in fields[9:11])
    if normal is None or tumor is None:
        return None
    if kind == "Somatic":
        passes = normal <= max_normal_freq and tumor >= min_tumor_freq
    elif kind == "Germline":
        passes = normal >= min_tumor_freq and tumor >= min_tumor_freq
    else:
        passes = normal >= min_tumor_freq and abs(tumor - 0.5) > abs(normal - 0.5)
    return kind, passes and probability <= p_value


def process_somatic(
    source: Path, *, min_tumor_freq: float = 0.10, max_normal_freq: float = 0.05, p_value: float = 0.05,
    gatk_gathered: bool = False,
) -> Path:
    """Write the six VarScan VCF outputs and return the high-confidence somatic VCF."""
    outputs = {(kind, high): source.with_name(f"{source.stem}.{kind}{'.hc' if high else ''}.vcf")
               for kind in _STATUS.values() for high in (False, True)}
    with TemporaryDirectory(prefix=".varscan-confidence-", dir=source.parent) as temporary:
        directory = Path(temporary)
        with ExitStack() as stack:
            streams = {key: stack.enter_context((directory / path.name).open("w", newline="\n"))
                       for key, path in outputs.items()}
            input_stream = stack.enter_context(source.open())
            for number, row in enumerate(input_stream, 1):
                if row.startswith("#"):
                    for stream in streams.values():
                        stream.write(row)
                    continue
                try:
                    decision = classify(row, min_tumor_freq, max_normal_freq, p_value, gatk_gathered=gatk_gathered)
                except (ValueError, IndexError) as error:
                    raise ValueError(f"{source}:{number}: invalid VarScan VCF record") from error
                if decision is not None:
                    kind, high = decision
                    streams[kind, False].write(row)
                    if high:
                        streams[kind, True].write(row)
        for path in outputs.values():
            (directory / path.name).replace(path)
    return outputs["Somatic", True]
