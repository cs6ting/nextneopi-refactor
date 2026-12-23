"""Produce validated fusion scores from the local NeoFuse image and native case inputs."""

import csv
from itertools import product
import json
from math import isfinite
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .fusion_reports import _alleles, _junction_peptides


_MODELS = "/home/neofuse/.local/share/mhcflurry/4/2.0.0/models_class1_pan/models.combined"
_TOOLS = "/usr/local/bin/source"


def _event_batches(proteins, lengths):
    jobs = {}
    for event, peptide, _, _ in _junction_peptides(proteins, lengths):
        jobs.setdefault((event, len(peptide)), []).append(peptide)
    return list(jobs.values())


def _numeric(text):
    if not isfinite(float(text)) or float(text) < 0:
        raise ValueError("Invalid fusion prediction")
    return text


def _class_i_rows(path, batches, alleles):
    expected = (pair for batch in batches for pair in product(alleles, batch))
    seen = {}
    with path.open(newline="") as stream:
        for key, row in zip(expected, csv.DictReader(stream), strict=True):
            if key != (row["allele"], row["peptide"]):
                raise ValueError("Unexpected class I prediction order or identity")
            value = _numeric(row["affinity"]), _numeric(row["rank"])
            if key in seen:
                if value != seen[key]:
                    raise ValueError("Event-dependent predictions cannot share a single score key")
                continue
            seen[key] = value
            yield key[1], key[0].removeprefix("HLA-"), *value, 0


def _mix_name(allele):
    return "/".join(a.replace("_", "*", 1).replace("_", ":") for a in allele.split("__"))


def _class_ii_rows(path, peptides, models):
    remaining = set(peptides)
    with path.open(newline="") as stream:
        for row in csv.DictReader((s for s in stream if not s.startswith("#")), delimiter="\t"):
            winner = row["BestAllele"]
            if winner not in models or row["%Rank_best"] != row["%Rank_" + winner]:
                raise ValueError("Inconsistent class II winner")
            if row["Peptide"] not in remaining:
                raise ValueError("Unexpected or duplicate class II prediction")
            remaining.remove(row["Peptide"])
            for model in models:
                yield row["Peptide"], _mix_name(model), "NA", _numeric(row["%Rank_" + model]), int(model == winner)
    if remaining:
        raise ValueError("Incomplete class II predictions")


def write_fusion_scores(proteins: Path, hla: Path, image: Path, output: Path, *,
                        class_i=(8, 9, 10, 11), class_ii=tuple(range(15, 26)), intra_op_threads: int = 1) -> None:
    """Generate one checked table. Fail before publication on unsupported or incomplete results."""
    if type(intra_op_threads) is not int or intra_op_threads < 1:
        raise ValueError("Expected a positive integer for TensorFlow intra-op threads")
    image = image.resolve(strict=True)
    if not image.is_file():
        raise ValueError("Expected a local NeoFuse image")
    calls = _alleles(hla)
    short = _event_batches(proteins, class_i) if calls["I"] else []
    long = list(dict.fromkeys(p for _, p, _, _ in _junction_peptides(proteins, class_ii))) if calls["II"] else []
    with TemporaryDirectory(dir=output.parent, prefix=".fusion-") as directory:
        work = Path(directory).resolve()
        env = dict(os.environ, APPTAINERENV_CUDA_VISIBLE_DEVICES="-1")
        for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                     "TF_NUM_INTEROP_THREADS"):
            env["APPTAINERENV_" + name] = "1"

        # The installed TensorFlow version changes the floating-point reduction
        # with this width, even with identical model files and peptide batches.
        env["APPTAINERENV_TF_NUM_INTRAOP_THREADS"] = str(intra_op_threads)

        def run(*argv):
            cmd = ["apptainer", "exec", "--cleanenv", "--no-home", "--pwd", str(work),
                   "-B", f"{work}:{work}", str(image), *argv]
            with (work / "predict.log").open("ab") as log:
                result = subprocess.run(cmd, env=env, cwd=work, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(f"NeoFuse {argv[0]} exited with status {result.returncode}")

        if short or long:
            (work / "calls.txt").write_text(hla.read_text())
            run("python3", f"{_TOOLS}/custom_hla_parser.py", "--custom_list", "calls.txt",
                "--output_dir", "./", "--sample_name", "case", "--supported_list", f"{_TOOLS}/hlaii_supported.txt",
                "--model_list", f"{_TOOLS}/hlaii_models.txt")
        table = work / "scores.tsv"
        with table.open("x", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("peptide", "allele", "affinity", "rank", "best_allele"))
            if short:
                alleles = ["HLA-" + a for a in (work / "case_HLA_Optitype.txt").read_text().split()]
                if alleles != ["HLA-" + a.removeprefix("HLA-") for a in calls["I"]]:
                    raise ValueError("Class I parser changed the case alleles or order")
                request = dict(batches=short, alleles=alleles, models=_MODELS)
                (work / "batches.json").write_text(json.dumps(request))
                (work / "predict.py").write_bytes(Path(__file__).with_name("fusion_predict.py").read_bytes())
                run("python3", "-B", "predict.py")
                writer.writerows(_class_i_rows(work / "class-I.csv", short, alleles))
            if long:
                supported = (work / "case_mixMHC2pred.txt").read_text().split()
                models = {_mix_name(a) for a in supported}
                if (not models or len(models) != len(supported) or
                        not models <= {a.removeprefix("HLA-") for a in calls["II"]}):
                    raise ValueError("No unambiguous supported class II models for the case")
                (work / "class-II.txt").write_text("\n".join(long) + "\n")
                run("MixMHC2pred", "-i", "class-II.txt", "-o", "class-II.tsv", "-a", *supported)
                writer.writerows(_class_ii_rows(work / "class-II.tsv", long, supported))
        table.replace(output)
