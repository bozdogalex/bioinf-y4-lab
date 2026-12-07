"""Înregistrați comparația celor trei metode în depozitul local MLflow."""
from pathlib import Path

import mlflow

EXPERIMENT = "BIOINF-Y4 Lab09"
METHODS = {
    "distance": ("raw_distance", "distance"),
    "logistic": ("logistic_regression", "distance,target_count,pathway_overlap"),
    "without_pathway": ("logistic_regression", "distance,target_count"),
}


def log_comparison(metrics, train, heldout, output_dir, tracking_dir, source, k):
    """Folosiți o rulare părinte pentru comparație și o rulare copil pentru fiecare metodă."""
    tracking_uri = Path(tracking_dir).resolve().as_uri()
    mlflow.set_tracking_uri(tracking_uri)
    mlflow.set_experiment(EXPERIMENT)
    train_ids = sorted(train.disease_id.unique().tolist())
    heldout_ids = sorted(heldout.disease_id.unique().tolist())
    with mlflow.start_run(run_name=source) as comparison:
        mlflow.log_params({
            "k": k,
            "split_unit": "disease",
            "train_diseases": len(train_ids),
            "heldout_diseases": len(heldout_ids),
            "heldout_pairs": len(heldout),
        })
        mlflow.set_tag("score_source", source)
        mlflow.log_dict({"train": train_ids, "heldout": heldout_ids}, "disease_split.json")
        for filename in ("metrics.csv", "rankings.csv"):
            mlflow.log_artifact(str(output_dir / filename))

        for method, (model, features) in METHODS.items():
            rows = metrics.loc[metrics.method.eq(method)]
            with mlflow.start_run(run_name=method, nested=True):
                mlflow.log_params({"method": method, "model": model, "features": features, "k": k})
                mlflow.set_tag("score_source", source)
                mlflow.log_metric("macro_recall_at5", float(rows.recall_at5.mean()))
                for row in rows.itertuples(index=False):
                    mlflow.log_metric(f"recall_at5/{row.disease_id}", float(row.recall_at5))

    print(f"Experiment MLflow: {EXPERIMENT}")
    print(f"ID-ul rulării părinte: {comparison.info.run_id}")
    print(f"URI MLflow: {tracking_uri}")
