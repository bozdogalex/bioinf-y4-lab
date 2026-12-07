"""Regenerați datele simulate. Tabelele CSV sunt incluse în laborator."""
from pathlib import Path
from random import Random
import sys

import networkx as nx
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from repurposing import DATA, module_distances


def build():
    rng = Random(31)
    graph = nx.Graph()
    n_diseases = 12
    proteins = [
        [f"P{group + 1:02d}_{slot:02d}" for slot in range(10)]
        for group in range(n_diseases)
    ]
    for group, block in enumerate(proteins):
        graph.add_edges_from((block[i], block[(i + 1) % 10]) for i in range(10))
        graph.add_edges_from((block[i], block[i + 3]) for i in (0, 3, 6))
        graph.add_edge(block[0], "HUB")
        graph.add_edge(block[9], proteins[(group + 1) % n_diseases][8])
    graph.add_edge("ISOLATE_A", "ISOLATE_B")
    flat = [protein for block in proteins for protein in block]
    target_rows, drug_rows, disease_rows, module_rows = [], [], [], []
    feature_rows, label_rows = [], []
    records, modules = {}, {}
    for group, block in enumerate(proteins):
        disease_id = f"D{group + 1:02d}"
        paths = {f"M{group + 1:02d}", f"C{group % 4 + 1:02d}"}
        module = [block[i] for i in (2, 4, 6)]
        split = "test" if (group + 1) % 3 == 0 else "train"
        disease_rows.append((disease_id, ";".join(sorted(paths)), split))
        module_rows.extend((disease_id, protein) for protein in module)
        modules[disease_id] = (module, paths)
        for slot in range(6):
            drug_id = f"R{group * 6 + slot + 1:03d}"
            other = proteins[(group + rng.randrange(2, n_diseases - 1)) % n_diseases]
            close = rng.sample(block, rng.choice((1, 2, 3)))
            mixed = [rng.choice(block), rng.choice(other)]
            external = rng.sample(other, 2)
            targets = (mixed, close, external, close, mixed, rng.sample(flat, 3))[slot]
            main = f"M{group + 1:02d}"
            context = f"C{group % 4 + 1:02d}"
            unrelated = f"M{(group + rng.randrange(1, n_diseases)) % n_diseases + 1:02d}"
            signatures = (
                {main, context},
                {main, context} if group % 4 else {unrelated, context},
                {main} if group % 2 else {main, context},
                {context, unrelated},
                {main, unrelated} if group % 3 else {context, unrelated},
                {unrelated},
            )
            pathway_terms = signatures[slot]
            drug_rows.append((drug_id, ";".join(sorted(pathway_terms))))
            target_rows.extend((drug_id, protein) for protein in sorted(targets))
            records[drug_id] = (targets, pathway_terms)
    for idx, (disease_id, (module, pathways)) in enumerate(modules.items()):
        distances = module_distances(graph, module)
        # Catalogul simulat conține trei asocieri cunoscute pentru fiecare boală.
        # Scenariile variază cazul cu adnotări mai slabe. Catalogul rămâne separat de graf.
        known_slots = {0, 1, 2 if idx % 3 else 4}
        known = {f"R{idx * 6 + slot + 1:03d}" for slot in known_slots}
        for drug_id, (targets, signature) in records.items():
            overlap = len(pathways & signature) / len(pathways | signature)
            distance = sum(distances[t] for t in targets) / len(targets)
            feature_rows.append((disease_id, drug_id, distance, len(targets), overlap))
            label_rows.append((disease_id, drug_id, "known" if drug_id in known else "unlabeled"))
    tables = {
        "proteins": (["protein_id"], [(node,) for node in sorted(graph.nodes)]),
        "interactions": (["protein_a", "protein_b"], sorted(tuple(sorted(e)) for e in graph.edges)),
        "drugs": (["drug_id", "pathways"], drug_rows),
        "diseases": (["disease_id", "pathways", "split"], disease_rows),
        "targets": (["drug_id", "protein_id"], target_rows),
        "modules": (["disease_id", "protein_id"], module_rows),
        "pair_features": (["disease_id", "drug_id", "distance", "target_count", "pathway_overlap"], feature_rows),
        "associations": (["disease_id", "drug_id", "status"], label_rows),
    }
    DATA.mkdir(exist_ok=True)
    for name, (columns, rows) in tables.items():
        pd.DataFrame(rows, columns=columns).to_csv(DATA / f"{name}.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    build()
