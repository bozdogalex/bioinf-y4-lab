"""Generează cohorta fictivă fără date reale sau fișiere externe."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"
ASSAYS = {"genotype": 4, "rna": 8, "protein": 6, "metabolite": 4}
RNA_GAPS = ({3, 15}, {0, 15, 19}, {1, 11, 16, 24})
PROTEIN_GAPS = ({1, 9, 16}, {1, 4, 8, 11, 15, 20, 27}, {0, 1, 5, 8, 11, 16, 19, 23, 26, 30, 34, 37})
METABOLITE_GAPS = ({3, 6, 9, 14}, {0, 2, 4, 8, 12, 16, 19, 22, 24, 27}, set(range(0, 40, 2)))


def build():
    rng = np.random.default_rng(128)
    samples, patients, splits, outcomes = [], [], [], []
    records = {layer: [] for layer in ASSAYS}
    for site_index, site in enumerate(("SITE_A", "SITE_B", "SITE_C")):
        test = set(rng.choice(40, size=12, replace=False))
        for ordinal in range(40):
            number = 40 * site_index + ordinal + 1
            patient = f"P{number:03d}"
            baseline = f"S{number:03d}_B"
            followup = f"S{number:03d}_F"
            rna_signal, protein_signal, noise = rng.normal(size=3)
            response = int(1.05 * rna_signal + 1.15 * protein_signal + 0.30 * noise > 0)
            patients.append((patient, site))
            samples.append((baseline, patient, "baseline", 0))
            splits.append((patient, "test" if ordinal in test else "train"))
            outcomes.append((patient, 56, response))

            genotype = rng.binomial(2, [0.30, 0.40, 0.48, 0.20])
            rna = rng.normal(scale=0.65, size=ASSAYS["rna"])
            rna[:4] += rna_signal * np.array([1.2, 0.8, -0.75, 0.55])
            rna += site_index * np.array([0.6, -0.25, 0.4, 0.2, 0.55, -0.45, 0.8, 0.5])
            protein = rng.normal(scale=0.65, size=ASSAYS["protein"])
            protein[:4] += protein_signal * np.array([1.2, -0.8, 0.75, 0.55])
            protein += site_index * np.array([-0.25, 0.35, 0.4, -0.2, -0.55, 0.8])
            metabolite = rng.normal(scale=0.8, size=ASSAYS["metabolite"])
            metabolite[:2] += [0.25 * rna_signal, -0.35 * protein_signal]
            records["genotype"].append((baseline, *genotype))
            if ordinal not in RNA_GAPS[site_index]:
                records["rna"].append((baseline, *rna))
            if ordinal not in PROTEIN_GAPS[site_index]:
                records["protein"].append((baseline, *protein))
            if ordinal not in METABOLITE_GAPS[site_index]:
                records["metabolite"].append((baseline, *metabolite))

            if ordinal % 4 == 1 or ordinal in RNA_GAPS[site_index]:
                samples.append((followup, patient, "followup", 14))
                # La control, markerul poate reflecta deja răspunsul simulat.
                # Excludem aceste valori din predicția făcută în ziua 0.
                marker_change = 2.5 * (2 * response - 1)
                follow_rna = rna + rng.normal(scale=0.25, size=len(rna))
                follow_protein = protein + rng.normal(scale=0.25, size=len(protein))
                follow_rna[0] += marker_change
                follow_protein[0] += marker_change
                records["rna"].append((followup, *follow_rna))
                records["protein"].append((followup, *follow_protein))

    tables = {
        "patients": pd.DataFrame(patients, columns=["patient_id", "site"]),
        "samples": pd.DataFrame(samples, columns=["sample_id", "patient_id", "visit", "collection_day"]),
        "splits": pd.DataFrame(splits, columns=["patient_id", "split"]),
        "outcomes": pd.DataFrame(outcomes, columns=["patient_id", "endpoint_day", "response"]),
        "twin_visits": pd.DataFrame(
            [("TWIN_01", visit, 7 * visit, marker) for visit, marker in enumerate((10, 12, 11, 9, 7))],
            columns=["series_id", "visit_index", "day", "marker"],
        ),
    }
    for layer, rows in records.items():
        features = [f"{layer}_{index:02d}" for index in range(1, ASSAYS[layer] + 1)]
        table = pd.DataFrame(rows, columns=["sample_id", *features])
        tables[layer] = table.sample(frac=1, random_state=23).reset_index(drop=True)
    return tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DATA)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for name, table in build().items():
        table.to_csv(args.out / f"{name}.csv", index=False, lineterminator="\n", float_format="%.8f")


if __name__ == "__main__":
    main()
