"""Comparați predicțiile pentru următoarea vizită, cu și fără actualizarea stării pe baza măsurătorilor."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from integrative import DATA, read_table

TRANSITION = 0.8
GAIN = 0.6


def forecast_visits(visits, gain=GAIN):
    ordered = visits.sort_values("visit_index").reset_index(drop=True)
    if len(ordered) < 2 or not ordered.visit_index.eq(range(len(ordered))).all():
        raise ValueError("Sunt necesare cel puțin două vizite, numerotate consecutiv de la zero.")
    if not ordered.day.diff().dropna().eq(7).all():
        raise ValueError("Modelul presupune un interval de șapte zile între măsurători.")
    marker = ordered.marker.to_numpy(dtype=float)
    if not np.isfinite(marker).all() or not 0 <= gain <= 1:
        raise ValueError("Valorile markerului trebuie să fie finite, iar ponderea corecției între 0 și 1.")
    updated = frozen = marker[0]
    rows = []
    for visit in ordered.iloc[1:].itertuples(index=False):
        # Calculăm predicțiile și erorile înainte de a actualiza starea cu măsurătoarea curentă.
        forecast_updated = TRANSITION * updated
        forecast_frozen = TRANSITION * frozen
        absolute_updated = abs(visit.marker - forecast_updated)
        absolute_frozen = abs(visit.marker - forecast_frozen)
        updated = forecast_updated + gain * (visit.marker - forecast_updated)
        frozen = forecast_frozen
        rows.append((
            visit.series_id, visit.visit_index, visit.day, visit.marker, forecast_updated,
            forecast_frozen, absolute_updated, absolute_frozen, updated,
        ))
    return pd.DataFrame(rows, columns=[
        "series_id", "visit_index", "day", "observed", "forecast_updated", "forecast_frozen",
        "abs_error_updated", "abs_error_frozen", "updated_state",
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/integrative/demo03"))
    args = parser.parse_args()
    visits = read_table(
        args.data, "twin_visits", ["series_id", "visit_index", "day", "marker"], ["series_id", "visit_index"]
    )
    results = pd.concat([forecast_visits(series) for _, series in visits.groupby("series_id")], ignore_index=True)
    args.out.mkdir(parents=True, exist_ok=True)
    results.to_csv(args.out / "visit_forecasts.csv", index=False)
    print(results.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(f"Eroarea absolută medie (MAE) cu actualizare:   {results.abs_error_updated.mean():.3f}")
    print(f"Eroarea absolută medie (MAE) fără actualizare: {results.abs_error_frozen.mean():.3f}")


if __name__ == "__main__":
    main()
