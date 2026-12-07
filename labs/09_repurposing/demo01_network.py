"""Urmăriți drumurile celor doi candidați și calculați referințele exacte."""
from itertools import combinations

import networkx as nx
import numpy as np

from repurposing import degree_pools, module_distances

MODULE = ("P1", "P2")
TARGETS = {"Medicamentul A": ("A1", "A2"), "Medicamentul B": ("B1", "B2")}
EDGES = [
    ("P1", "P2"), ("H", "P1"), ("S", "P2"),
    *(("H", p) for p in ("A1", "A2", "L1", "L2", "L3", "L4", "X")),
    ("S", "B1"), ("S", "B2"), ("B1", "U1"), ("B2", "U2"),
    ("X", "Y"), ("Y", "Z"), ("Z", "V"), ("V", "W"), ("W", "Q"),
]


def main():
    graph = nx.Graph(EDGES)
    distances = module_distances(graph, MODULE)
    pools = degree_pools(graph, distances, MODULE)
    for name, targets in TARGETS.items():
        print(f"\n{name}")
        for target in targets:
            path = min(
                (nx.shortest_path(graph, target, member) for member in MODULE), key=len
            )
            print(f"  {' -> '.join(path)} ({len(path) - 1} muchii)")
        observed = np.mean([distances[p] for p in targets])
        degree = graph.degree(targets[0])
        assert all(graph.degree(p) == degree for p in targets)
        controls = [
            np.mean([distances[p] for p in pair])
            for pair in combinations(pools[degree], len(targets))
        ]
        mean = float(np.mean(controls))
        sd = float(np.std(controls))
        lower = int(np.count_nonzero(np.asarray(controls) <= observed))
        print(f"  distanță observată={observed:.3f} | media referinței={mean:.3f} | z={(observed-mean)/sd:.3f}")
        print(f"  valori de referință cel mult egale cu distanța observată: {lower}/{len(controls)}")


if __name__ == "__main__":
    main()
