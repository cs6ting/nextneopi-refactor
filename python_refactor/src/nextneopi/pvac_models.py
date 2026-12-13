"""Model capabilities and inference adapters for the pinned pVAC installation."""

from dataclasses import dataclass
from importlib.metadata import distribution
from pathlib import Path
from tempfile import NamedTemporaryFile


_CLASS_II_HETERODIMERS = (
    ("DMA", "DMB"), ("DOA", "DOB"), ("DPA1", "DPB1"), ("DQA1", "DQB1"), ("DQA2", "DQB2"),
    *(("DRA", f"DRB{i}") for i in range(1, 6)),
)
_EL_METHODS = {"NetMHCpanEL", "NetMHCIIpanEL", "BigMHC_EL", "BigMHC_IM", "DeepImmuno"}


@dataclass(frozen=True)
class ModelClass:
    label: str
    alleles: tuple[str, ...]
    models: dict
    flurry_state: str | None
    el_only: bool


@dataclass(frozen=True)
class ModelJob:
    model: str
    allele: str
    length: int
    fasta: Path
    output: Path
    log: Path
    netmhciipan_version: str
    iedb_executable: str | None
    retries: int
    deepimmuno_assets: Path | None = None
    mhcflurry_assets: Path | None = None
    mhcnuggets_assets: Path | None = None
    bigmhc_assets: Path | None = None
    bigmhc_reference_fasta: Path | None = None


def installed_tools() -> Path:
    package = distribution("pvactools")
    if package.version != "5.3.0":
        raise ValueError(f"Expected pVACtools model adapters 5.3.0, found {package.version}")
    return Path(package.locate_file("pvactools/tools"))


def _model_groups(catalog, algorithms, alleles):
    requested = set(algorithms)
    by_class = tuple(set(kind.prediction_methods()) for kind in (catalog.MHCI, catalog.MHCII))
    invalid = requested.difference(*by_class, {"all", "all_class_i", "all_class_ii"})
    if invalid:
        raise ValueError(f"Unknown pVAC models: {', '.join(sorted(invalid))}")
    permitted_alleles = tuple(set(kind.all_valid_allele_names()) for kind in (catalog.MHCI, catalog.MHCII))
    chosen = set(alleles)
    for alpha, beta in _CLASS_II_HETERODIMERS:
        for left in alleles:
            if left.startswith(alpha):
                chosen.update(f"{left}-{right}" for right in alleles if right.startswith(beta)
                              and f"{left}-{right}" in permitted_alleles[1])
    species = {catalog.PredictionClass.species_for_allele(allele) for allele in chosen
               if allele in permitted_alleles[0] or allele in permitted_alleles[1]}
    if len(species) > 1:
        raise ValueError("Requested pVAC alleles are not from the same species")

    groups = []
    for label, possible, supported in zip(("I", "II"), by_class, permitted_alleles, strict=True):
        options = possible if {"all", f"all_class_{label.lower()}"} & requested else possible & requested
        selected = tuple(sorted(chosen & supported))
        if not options or not selected:
            continue
        affinity, el = "MHCflurry" in options, "MHCflurryEL" in options
        flurry = ("both" if el else "BA_only") if affinity else ("EL_only" if el else None)
        el_only = options <= (_EL_METHODS | {"MHCflurryEL"})
        names = sorted(options - {"MHCflurryEL"})
        if el and not affinity:
            names.insert(sorted(options).index("MHCflurryEL"), "MHCflurry")
        models = {name: getattr(catalog, name)() for name in names}
        groups.append(ModelClass(label, selected, models, flurry, el_only))
    return groups, next(iter(species), None)


def model_groups(algorithms, alleles, netmhciipan_version):
    from pvactools.lib import prediction_class as catalog

    catalog.NetMHCIIVersion.netmhciipan_version = netmhciipan_version
    return _model_groups(catalog, algorithms, alleles)


def predict_model(job: ModelJob):
    if job.model == "BigMHC_IM" and job.bigmhc_assets is not None:
        from .bigmhc_native import reply

        contents = reply(job.bigmhc_assets, job.fasta, job.allele, job.length,
                         reference_fasta=job.bigmhc_reference_fasta)
        return _write_reply(job.output, contents, "w")

    if job.model in {"MHCnuggetsI", "MHCnuggetsII"} and job.mhcnuggets_assets is not None:
        from .mhcnuggets_native import configured_scorer, write_pvac_reply

        mhc_class = job.model.removeprefix("MHCnuggets")
        scorer = configured_scorer(job.mhcnuggets_assets, mhc_class, job.allele)
        write_pvac_reply(scorer, job.fasta, job.allele, job.length, job.output)
        return job.output

    if job.model == "MHCflurry" and job.mhcflurry_assets is not None:
        from .mhcflurry_native import reply

        return _write_reply(job.output, reply(job.mhcflurry_assets, job.fasta, job.allele, job.length), "w")

    if job.model == "DeepImmuno" and job.deepimmuno_assets is not None:
        from .deepimmuno import reply

        return _write_reply(job.output, reply(job.deepimmuno_assets, job.fasta, job.allele, job.length), "w")

    from pvactools.lib import prediction_class as catalog

    catalog.NetMHCIIVersion.netmhciipan_version = job.netmhciipan_version
    model = getattr(catalog, job.model)()
    args = (str(job.fasta), job.allele, job.length, job.iedb_executable, job.retries)
    kwargs = {"tmp_dir": str(job.output.parent), "log_dir": str(job.log)}
    try:
        contents, mode = model.predict(*args, **kwargs)
    except Exception as error:
        # One binding adapter can intermittently return a partial batch.
        if str(error) != "len(peptide_list) != len(scores)":
            raise
        contents, mode = model.predict(*args, **kwargs)
    return _write_reply(job.output, contents, mode)


def _write_reply(output: Path, contents, mode: str) -> Path:
    binary = mode != "pandas" and "b" in mode
    with NamedTemporaryFile(mode="wb" if binary else "w", encoding=None if binary else "utf-8",
                            dir=output.parent, delete=False) as stream:
        staged = Path(stream.name)
        try:
            if mode == "pandas":
                contents.to_csv(stream, index=False, sep="\t")
            else:
                stream.write(contents)
            stream.close()
            staged.replace(output)
        finally:
            staged.unlink(missing_ok=True)
    return output


def predict_cleavage(source, fasta, output, method, threshold, file_type):
    from pvactools.lib.net_chop import NetChop

    NetChop(str(source), str(fasta), str(output), method, str(threshold), file_type).execute()


def predict_stability(source, output, file_type, metric, *, assets=None, el_only=False):
    if assets is not None:
        from collections import defaultdict
        import csv
        from .candidate_filter import Settings
        from .netmhcstabpan import predict
        from .pvac_reports import STABILITY_FIELDS, add_stability_scores

        peptide_field = "Epitope Seq" if file_type == "pVACsplice" else "MT Epitope Seq"
        by_allele = defaultdict(dict)
        with source.open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                by_allele[row["HLA Allele"]][row[peptide_field]] = None
        scores = {}
        for allele, sequences in by_allele.items():
            peptides = tuple(sequences)
            results = predict(assets, allele, peptides)
            for peptide, values in zip(peptides, results, strict=True):
                scores[allele, peptide] = dict(zip(STABILITY_FIELDS, values, strict=True))
        add_stability_scores(source, output, Settings(metric=metric, file_type=file_type), scores,
                             el_only=el_only, file_type=file_type)
        return

    from pvactools.lib.netmhc_stab import NetMHCStab

    NetMHCStab(str(source), str(output), file_type, metric).execute()
