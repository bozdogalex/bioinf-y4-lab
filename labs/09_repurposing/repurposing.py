"""Încărcarea datelor, validarea și evaluarea clasamentelor."""
from dataclasses import dataclass
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"
FEATURES = ["distance", "target_count", "pathway_overlap"]
KEY = ["disease_id", "drug_id"]
K = 5


@dataclass(frozen=True)
class Inputs:
    graph: nx.Graph
    targets: dict
    modules: dict
    drugs: pd.DataFrame
    diseases: pd.DataFrame
    pairs: pd.DataFrame


def _read(root, name, columns, key):
    table = pd.read_csv(root / f"{name}.csv", keep_default_na=False)
    if list(table.columns) != columns or table.empty or table.duplicated(key).any():
        raise ValueError(f"{name}: se așteaptă coloanele {columns} și chei unice {key}")
    if table.eq("").any().any():
        raise ValueError(f"{name}: există câmpuri goale")
    return table


def load_inputs(root=DATA):
    """Validați identificatorii și acoperirea tuturor perechilor înainte de analiză."""
    root = Path(root)
    proteins = _read(root, "proteins", ["protein_id"], ["protein_id"])
    edges = _read(root, "interactions", ["protein_a", "protein_b"], ["protein_a", "protein_b"])
    drugs = _read(root, "drugs", ["drug_id", "pathways"], ["drug_id"])
    diseases = _read(root, "diseases", ["disease_id", "pathways", "split"], ["disease_id"])
    target_rows = _read(root, "targets", ["drug_id", "protein_id"], ["drug_id", "protein_id"])
    module_rows = _read(root, "modules", ["disease_id", "protein_id"], ["disease_id", "protein_id"])
    features = _read(root, "pair_features", KEY + FEATURES, KEY)
    labels = _read(root, "associations", KEY + ["status"], KEY)
    protein_ids = set(proteins.protein_id)
    edge_pairs = [tuple(sorted(row)) for row in edges.itertuples(index=False, name=None)]
    if (
        not set(edges.to_numpy().ravel()) <= protein_ids
        or any(a == b for a, b in edge_pairs)
        or len(set(edge_pairs)) != len(edges)
    ):
        raise ValueError("Tabelul de interacțiuni conține muchii invalide sau duplicate.")
    graph = nx.Graph()
    graph.add_nodes_from(sorted(protein_ids))
    graph.add_edges_from(edge_pairs)
    targets = target_rows.groupby("drug_id")["protein_id"].agg(tuple).to_dict()
    modules = module_rows.groupby("disease_id")["protein_id"].agg(tuple).to_dict()
    if set(targets) != set(drugs.drug_id) or set(modules) != set(diseases.disease_id):
        raise ValueError("În tabelele de apartenență lipsesc medicamente sau boli ori apar identificatori necunoscuți.")
    if not (set(target_rows.protein_id) | set(module_rows.protein_id)) <= protein_ids:
        raise ValueError("În tabelele de apartenență apare o proteină necunoscută.")
    if set(diseases.split) != {"train", "test"}:
        raise ValueError("Partiția fixă pe boli trebuie să includă stările train și test.")
    expected = {(d, r) for d in modules for r in targets}
    for table in (features, labels):
        if set(table[KEY].itertuples(index=False, name=None)) != expected:
            raise ValueError("Tabelele trebuie să includă exact toate perechile boală × medicament.")
    if set(labels.status) != {"known", "unlabeled"}:
        raise ValueError("Tabelul de etichete trebuie să conțină perechi known și unlabeled.")
    if not set(labels.loc[labels.status.eq("known"), "disease_id"]) == set(modules):
        raise ValueError("Fiecare boală trebuie să aibă cel puțin o asociere cunoscută.")
    values = features[FEATURES].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Predictorii trebuie să aibă valori finite și nenegative.")
    pairs = features.merge(labels, on=KEY, validate="one_to_one").merge(
        diseases[["disease_id", "split"]], on="disease_id", validate="many_to_one"
    )
    return Inputs(graph, targets, modules, drugs, diseases, pairs.sort_values(KEY).reset_index(drop=True))


def module_distances(graph, module):
    """Calculați într-o singură căutare distanța minimă de la modul."""
    module = tuple(module)
    if not module or not set(module) <= graph.nodes:
        raise ValueError("Modulul trebuie să conțină cel puțin o proteină și toate trebuie să apară în graf.")
    return nx.multi_source_dijkstra_path_length(graph, module, weight=None)


def degree_pools(graph, distances, module):
    """Grupați după grad proteinele accesibile din afara modulului."""
    module = set(module)
    pools = {}
    for protein in sorted(set(distances) - module):
        pools.setdefault(graph.degree(protein), []).append(protein)
    return pools


def rank_and_measure(heldout, scores, method):
    """Ordonați descrescător scorurile fiecărei boli și departajați după ID-ul medicamentului."""
    if set(heldout.split) != {"test"} or heldout.duplicated(KEY).any():
        raise ValueError("Furnizați doar perechile distincte din setul de test.")
    scores = np.asarray(scores)
    if scores.shape != (len(heldout),) or not np.isfinite(scores).all():
        raise ValueError("Furnizați un scor finit pentru fiecare pereche din setul de test.")
    ranked = heldout[KEY + ["status"]].assign(score=scores, method=method).sort_values(
        ["disease_id", "score", "drug_id"], ascending=[True, False, True]
    )
    ranked["rank"] = ranked.groupby("disease_id").cumcount() + 1
    rows = []
    for disease_id, group in ranked.groupby("disease_id", sort=True):
        known = int(group.status.eq("known").sum())
        if not known:
            raise ValueError(f"Nu există asocieri cunoscute pentru {disease_id}.")
        recovered = int(group.loc[group["rank"] <= K, "status"].eq("known").sum())
        rows.append((method, disease_id, recovered, known, recovered / known))
    return ranked, pd.DataFrame(rows, columns=["method", "disease_id", "known_in_top5", "known_total", "recall_at5"])


def write_rankings(results, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    ranked, metrics = zip(*results)
    ranked = pd.concat(ranked, ignore_index=True)
    metrics = pd.concat(metrics, ignore_index=True)
    ranked.to_csv(output_dir / "rankings.csv", index=False)
    metrics.to_csv(output_dir / "metrics.csv", index=False)
    print(metrics.to_string(index=False))
    print("\nMacro recall@5 (media valorilor pe boli):")
    print(metrics.groupby("method").recall_at5.mean().to_string())
    return ranked, metrics
