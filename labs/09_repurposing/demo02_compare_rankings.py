"""Reconstruiți clasamentele din prezentare pe baza scorurilor salvate pentru test."""
import argparse
from pathlib import Path

import pandas as pd

from repurposing import DATA, K, KEY, load_inputs, rank_and_measure, write_rankings
from tracking import log_comparison


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/demo02"))
    parser.add_argument("--tracking-dir", type=Path, default=Path("mlruns"))
    args = parser.parse_args()
    pairs = load_inputs(args.data).pairs
    train = pairs.loc[pairs.split.eq("train")]
    heldout = pairs.loc[pairs.split.eq("test")]
    scores = pd.read_csv(args.data / "reference_scores.csv")
    if set(scores.columns) != set(KEY + ["logistic", "without_pathway"]):
        raise ValueError("Coloanele din fișierul cu scoruri de referință au denumiri neașteptate.")
    if set(scores[KEY].itertuples(index=False, name=None)) != set(
        heldout[KEY].itertuples(index=False, name=None)
    ):
        raise ValueError("Scorurile de referință trebuie să corespundă exact perechilor din setul de test.")
    heldout = heldout.merge(scores, on=KEY, validate="one_to_one")
    distance = rank_and_measure(heldout, -heldout.distance, "distance")
    full = rank_and_measure(heldout, heldout.logistic, "logistic")
    ablated = rank_and_measure(heldout, heldout.without_pathway, "without_pathway")
    ranked, metrics = write_rankings([distance, full, ablated], args.out)
    log_comparison(metrics, train, heldout, args.out, args.tracking_dir, "demo02_frozen_scores", K)
    first = heldout.disease_id.iloc[0]
    print(f"\n{first}: primele cinci poziții pentru fiecare metodă")
    print(ranked.loc[ranked.disease_id.eq(first) & ranked["rank"].le(5)].to_string(index=False))
    compare = (
        ranked.loc[ranked.disease_id.eq(first) & ranked.status.eq("known")]
        .pivot(index="drug_id", columns="method", values="rank")
    )
    print(f"\n{first}: pozițiile asocierilor cunoscute")
    print(compare.to_string())


if __name__ == "__main__":
    main()
