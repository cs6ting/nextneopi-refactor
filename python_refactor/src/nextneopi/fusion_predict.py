"""Run inside the configured NeoFuse image using its Python 3.6 interpreter."""

import csv
from itertools import product
import json
from pathlib import Path


def main():
    import pandas as pd
    from mhcflurry import Class1AffinityPredictor, Class1PresentationPredictor

    request = json.loads(Path("batches.json").read_text())
    alleles = request["alleles"]
    predictor = Class1PresentationPredictor(
        affinity_predictor=Class1AffinityPredictor.load(request["models"]))
    with open("class-I.csv", "x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("allele", "peptide", "affinity", "rank"))
        for peptides in request["batches"]:
            # Match predict_command --affinity-only, including allele-major order.
            frame = pd.DataFrame(list(product(alleles, peptides)), columns=["allele", "peptide"])
            result = predictor.predict_affinity(
                peptides=frame.peptide.values, alleles={a: [a] for a in alleles},
                sample_names=frame.allele, throw=True, include_affinity_percentile=True)
            if len(result) != len(frame):
                raise ValueError("Incomplete class I prediction batch")
            writer.writerows(zip(frame.allele, frame.peptide, result.affinity, result.affinity_percentile))


if __name__ == "__main__":
    main()
