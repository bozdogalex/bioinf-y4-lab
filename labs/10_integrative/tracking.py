"""Înregistrăm comparația dintre cele trei modele într-un singur experiment MLflow local."""
from pathlib import Path

import mlflow

from integrative import DECISION_THRESHOLD, MODELS

EXPERIMENT = "BIOINF-Y4 Lab10"


def log_comparison(metrics, train, test, out, tracking_dir, source):
    uri = Path(tracking_dir).resolve().as_uri()
    mlflow.set_tracking_uri(uri)
    mlflow.set_experiment(EXPERIMENT)
    with mlflow.start_run(run_name=source) as parent:
        mlflow.log_params({
            "train_patients": len(train),
            "test_patients": len(test),
            "split_unit": "patient",
            "assay_visit": "baseline",
            "decision_threshold": DECISION_THRESHOLD,
        })
        mlflow.log_dict({
            "train_patient_ids": sorted(train.patient_id.tolist()),
            "test_patient_ids": sorted(test.patient_id.tolist()),
        }, "split_manifest.json")
        for filename in ("predictions.csv", "metrics.csv"):
            mlflow.log_artifact(str(out / filename))
        for row in metrics.itertuples(index=False):
            with mlflow.start_run(run_name=row.method, nested=True):
                mlflow.log_params({
                    "features": ",".join(MODELS[row.method]),
                    "feature_count": len(MODELS[row.method]),
                    "classifier": "logistic_regression",
                })
                mlflow.log_metrics({
                    "roc_auc": row.roc_auc,
                    "balanced_accuracy": row.balanced_accuracy,
                })
    print(f"Experiment MLflow: {EXPERIMENT}")
    print(f"ID-ul rulării părinte: {parent.info.run_id}")
    print(f"URI pentru stocarea rulărilor: {uri}")
