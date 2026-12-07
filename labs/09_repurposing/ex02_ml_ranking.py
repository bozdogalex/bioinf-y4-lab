"""Schelet pentru clasamente pe boli de test și analiză prin eliminarea unui predictor."""
import argparse
from pathlib import Path
import sys

LAB_DIR = next(path for path in Path(__file__).resolve().parents if (path / "repurposing.py").is_file())
sys.path.insert(0, str(LAB_DIR))
from repurposing import DATA, FEATURES, K, load_inputs, rank_and_measure, write_rankings  # noqa: E402


def train_ranker(train_features, proxy_labels):
    """Antrenați și întoarceți un pipeline cu scalare și regresie logistică."""
    # TODO 1: ajustați StandardScaler și LogisticRegression(max_iter=1000)
    # în același pipeline, pe predictorii și etichetele de antrenare furnizate.
    raise NotImplementedError("TODO 1: antrenați modelul de ordonare")


def score_heldout(model, heldout_features):
    """Întoarceți un scor pe pereche din test, cu scorurile mari pe primele poziții."""
    # TODO 2: folosiți scorul continuu pentru eticheta de lucru 1.
    # Păstrați ordinea rândurilor. Clasele 0 și 1 ar produce multe egalități.
    raise NotImplementedError("TODO 2: calculați scorurile pentru perechile din test")


def compare_rankers(train, heldout):
    """Întoarceți trei perechi de tabele, fiecare cu clasament și metrici pe boli."""
    # TODO 3: comparați distanța brută, modelul complet și un model antrenat
    # de la zero fără predictorul pathway_overlap. Apelați rank_and_measure()
    # pentru fiecare metodă. Folosiți train.status == "known" pentru a marca
    # asocierile cunoscute cu 1 și celelalte perechi cu 0.
    # Doar funcția de evaluare folosește heldout.status. Păstrați aceiași
    # candidați, aceeași partiție, aceeași regulă de ordonare și aceeași valoare k.
    # Folosiți numele de metodă 'distance', 'logistic' și 'without_pathway'.
    raise NotImplementedError("TODO 3: comparați distanța brută și cele două modele")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/ex02"))
    parser.add_argument("--tracking-dir", type=Path, default=Path("mlruns"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    pairs = load_inputs(args.data).pairs
    train = pairs.loc[pairs.split.eq("train")]
    heldout = pairs.loc[pairs.split.eq("test")]
    if args.check_input:
        print(f"Antrenare: {train.disease_id.nunique()} boli, {len(train)} perechi")
        print(f"Test: {heldout.disease_id.nunique()} boli, {len(heldout)} perechi")
        print(f"Predictori: {', '.join(FEATURES)}")
        return
    from tracking import log_comparison

    _, metrics = write_rankings(compare_rankers(train, heldout), args.out)
    log_comparison(metrics, train, heldout, args.out, args.tracking_dir, "exercise02", K)


if __name__ == "__main__":
    main()
