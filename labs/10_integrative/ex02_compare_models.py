"""Schelet pentru compararea modelelor bazate pe ARN, pe proteine și pe ambele tipuri de date."""
import argparse
from pathlib import Path
import sys

LAB_DIR = next(path for path in Path(__file__).resolve().parents if (path / "integrative.py").is_file())
sys.path.insert(0, str(LAB_DIR))
from integrative import DATA, MODELS, evaluate, load_model_cohort, write_results  # noqa: E402


def fit_model(features, outcome):
    """Returnați un pipeline ajustat exclusiv pe datele de antrenare."""
    # TODO 1: includeți în același pipeline StandardScaler și
    # LogisticRegression(max_iter=1000). Antrenați-l pe datele primite.
    raise NotImplementedError("TODO 1: antrenați modelul pe setul de antrenare")


def positive_scores(model, features):
    """Returnați câte un scor continuu pentru clasa 1 pentru fiecare pacient din test."""
    # TODO 2: selectați coloana clasei pozitive din rezultatul predict_proba.
    # Păstrați ordinea rândurilor. Funcția de evaluare va aplica pragul de decizie.
    raise NotImplementedError("TODO 2: calculați scorurile pacienților din test")


def compare_models(train, test):
    """Returnați rezultatul apelului evaluate() pentru fiecare dintre cele trei modele."""
    # TODO 3: pentru fiecare pereche (method, columns) din MODELS, antrenați un model
    # nou pe train[columns] și train.response. Calculați scorurile pe test[columns]
    # și apelați evaluate(test, scores, method). Folosiți aceiași pacienți pentru
    # toate modelele. Excludeți din predictori identificatorii, site, split și response.
    raise NotImplementedError("TODO 3: comparați cele trei modele pe aceiași pacienți")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/integrative/ex02"))
    parser.add_argument("--tracking-dir", type=Path, default=Path("mlruns"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    cohort = load_model_cohort(args.data)
    train = cohort.loc[cohort.split.eq("train")]
    test = cohort.loc[cohort.split.eq("test")]
    if args.check_input:
        print(f"Cohorta comună din ziua 0: {len(train)} de pacienți la antrenare, {len(test)} la test")
        for method, columns in MODELS.items():
            print(f"{method}: {len(columns)} predictori")
        return
    from tracking import log_comparison

    _, metrics = write_results(compare_models(train, test), args.out)
    log_comparison(metrics, train, test, args.out, args.tracking_dir, "exercise02")


if __name__ == "__main__":
    main()
