"""Verificați în registrul probelor ce analize are un pacient fictiv la fiecare vizită."""
import argparse
from pathlib import Path

from integrative import DATA, load_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--patient", default="P002")
    args = parser.parse_args()
    data = load_inputs(args.data)
    samples = data.samples.loc[data.samples.patient_id.eq(args.patient)].sort_values("collection_day")
    if samples.empty:
        parser.error(f"Pacientul {args.patient} lipsește din registru.")
    site = data.patients.set_index("patient_id").at[args.patient, "site"]
    display = samples[["sample_id", "visit", "collection_day"]].copy()
    for name, table in data.assays.items():
        display[name] = display.sample_id.isin(table.sample_id)
    print(f"{args.patient} la centrul {site} – analize disponibile pentru fiecare probă")
    print(display.to_string(index=False))
    day_zero = display.loc[display.visit.eq("baseline")].iloc[0]
    same_day = bool(day_zero.rna and day_zero.protein)
    print(f"Avem date despre ARN și proteine în ziua 0? {'Da' if same_day else 'Nu'}")
    print("Analizele din ziua 14 corespund vizitei de control.")


if __name__ == "__main__":
    main()
