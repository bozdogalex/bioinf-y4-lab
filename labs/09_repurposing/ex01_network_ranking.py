"""Schelet pentru distanțele în graf și modelul nul cu potrivire după grad."""
import argparse
from collections import Counter
from pathlib import Path
import sys

import networkx as nx
import numpy as np
import pandas as pd

LAB_DIR = next(path for path in Path(__file__).resolve().parents if (path / "repurposing.py").is_file())
sys.path.insert(0, str(LAB_DIR))
from repurposing import DATA, degree_pools, load_inputs, module_distances  # noqa: E402


def observed_proximity(targets, distances):
    """Întoarceți distanța medie până la modul sau None dacă lipsește un drum."""
    # TODO 1: căutați fiecare țintă în dicționarul de distanțe.
    # Păstrați și distanțele zero, pentru țintele din modul.
    # Dacă lipsește o distanță, media pe țintele rămase schimbă numitorul.
    raise NotImplementedError("TODO 1: calculați proximitatea observată în graf")


def matched_distances(target_degrees, pools, distances, replicates, rng):
    """Întoarceți un vector de distanțe medii, câte una pentru fiecare replicare."""
    # TODO 2: target_degrees este un Counter cu numărul de ținte de fiecare grad.
    # Pentru fiecare replicare și grad, folosiți rng.choice(..., replace=False).
    # Grupele sunt disjuncte, deci proteinele rămân distincte atunci când le reuniți.
    # Dacă o grupă este prea mică, ridicați ValueError.
    raise NotImplementedError("TODO 2: simulați modelul nul cu potrivire după grad")


def describe_match(observed, null_scores):
    """Întoarceți media referinței și scorul z, cu None dacă varianța e zero."""
    # TODO 3: scădeți media referinței din distanța observată, apoi împărțiți
    # la deviația standard a distribuției simulate (ddof=0).
    raise NotImplementedError("TODO 3: calculați media referinței și proximitatea standardizată")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--disease", default="D03")
    parser.add_argument("--replicates", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", type=Path, default=Path("outputs/ex01"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error("--replicates trebuie să fie cel puțin 2")
    inputs = load_inputs(args.data)
    if args.disease not in inputs.modules:
        parser.error(f"boală necunoscută: {args.disease}")
    graph, module = inputs.graph, inputs.modules[args.disease]
    distances = module_distances(graph, module)
    pools = degree_pools(graph, distances, module)
    if args.check_input:
        print(f"{args.disease}: {len(module)} proteine în modul, {len(distances)} proteine accesibile, "
              f"{len(inputs.targets)} medicamente candidate și {len(pools)} grupe de grad.")
        return

    rng = np.random.default_rng(args.seed)
    rows = []
    for drug_id, targets in sorted(inputs.targets.items()):
        count = len(targets)
        raw = observed_proximity(targets, distances)
        if raw is None:
            rows.append((drug_id, count, None, None, None, "unreachable"))
            continue
        degrees = Counter(graph.degree(protein) for protein in targets)
        if any(len(pools.get(degree, ())) < count for degree, count in degrees.items()):
            rows.append((drug_id, count, raw, None, None, "insufficient_degree_pool"))
            continue
        null = matched_distances(degrees, pools, distances, args.replicates, rng)
        null_mean, z_score = describe_match(raw, null)
        rows.append((drug_id, count, raw, null_mean, z_score, "ok" if z_score is not None else "constant_null"))
    ranking = pd.DataFrame(rows, columns=["drug_id", "target_count", "distance", "null_mean", "z_score", "status"])
    ranking["raw_rank"] = sorted_ranks(ranking, "distance")
    ranking["matched_rank"] = sorted_ranks(ranking, "z_score")
    args.out.mkdir(parents=True, exist_ok=True)
    ranking.sort_values(["matched_rank", "drug_id"]).to_csv(args.out / "network_ranking.csv", index=False)
    path_rows = []
    for drug_id, targets in sorted(inputs.targets.items()):
        for target in targets:
            if target not in distances:
                continue
            nearest = min(
                (nx.shortest_path(graph, target, p) for p in module if nx.has_path(graph, target, p)),
                key=lambda path: (len(path), path),
            )
            path_rows.append((drug_id, target, nearest[-1], len(nearest) - 1, " -> ".join(nearest)))
    pd.DataFrame(path_rows, columns=["drug_id", "target", "disease_protein", "distance", "path"]).to_csv(
        args.out / "network_paths.csv", index=False
    )
    print(ranking.sort_values(["matched_rank", "drug_id"]).head(10).to_string(index=False))


def sorted_ranks(frame, column):
    """Ordonați crescător după scor, apoi după ID-ul medicamentului la egalitate."""
    order = frame.loc[frame[column].notna()].sort_values([column, "drug_id"]).index
    return pd.Series(range(1, len(order) + 1), index=order, dtype="Int64").reindex(frame.index)


if __name__ == "__main__":
    main()
