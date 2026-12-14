"""Schelet pentru analiza datelor disponibile în ziua 0, pe tipuri de analize și centre."""
import argparse
from pathlib import Path
import sys

LAB_DIR = next(path for path in Path(__file__).resolve().parents if (path / "integrative.py").is_file())
sys.path.insert(0, str(LAB_DIR))
from integrative import DATA, load_inputs  # noqa: E402


def align_to_baseline(assay, samples):
    """Returnați câte un rând pentru fiecare pacient cu această analiză în ziua 0."""
    # TODO 1: uniți tabelul cu registrul probelor pe sample_id și selectați
    # vizita inițială (baseline). Păstrați patient_id, sample_id și predictorii
    # din tabelul original. Un pacient poate avea analiza doar la control.
    raise NotImplementedError("TODO 1: selectați rezultatele analizelor din ziua 0")


def build_availability(patients, aligned):
    """Păstrați toți pacienții și marcați analizele disponibile pentru fiecare."""
    # TODO 2: păstrați patient_id, site și split. Pentru fiecare cheie din
    # dicționarul aligned, adăugați o coloană booleană de forma {assay}_present.
    # Adăugați și rna_protein, cu valoarea True dacă pacientul are în ziua 0
    # atât date de expresie ARN, cât și date despre abundența proteinelor.
    raise NotImplementedError("TODO 2: construiți tabelul de disponibilitate pe pacienți")


def summarize_sites(availability):
    """Returnați câte un rând pe centru cu numărul de pacienți înregistrați și analizați."""
    # TODO 3: includeți site, patients, genotype_present, rna_present,
    # protein_present, metabolite_present, rna_protein și rna_protein_fraction.
    # Pentru fracție, folosiți la numitor toți pacienții centrului, înainte de filtrare.
    raise NotImplementedError("TODO 3: calculați câți pacienți rămân din fiecare centru")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/integrative/ex01"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    data = load_inputs(args.data)
    if args.check_input:
        print(f"{len(data.patients)} de pacienți, {len(data.samples)} de probe, {data.patients.site.nunique()} centre.")
        for layer, assay in data.assays.items():
            print(f"{layer}: {len(assay)} de înregistrări înainte de filtrarea după vizită")
        return
    aligned = {name: align_to_baseline(table, data.samples) for name, table in data.assays.items()}
    availability = build_availability(data.patients, aligned)
    summary = summarize_sites(availability)
    args.out.mkdir(parents=True, exist_ok=True)
    availability.to_csv(args.out / "availability.csv", index=False)
    summary.to_csv(args.out / "site_coverage.csv", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
