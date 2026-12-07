"""Verify the three-score Holm adjustment from the archived unadjusted P values."""
from pathlib import Path
import csv
import math

def verify(root):
    candidates = list(root.rglob("regulon_summary.csv"))
    if len(candidates) != 1:
        raise ValueError("Extract the supplement into its own directory before running this check.")
    with candidates[0].open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 3 or {row["tf"] for row in rows} != {"CIITA", "STAT1", "IRF1"}:
        raise ValueError("Expected exactly the three regulator target scores.")
    missing = [row["tf"] for row in rows if not row["p"]]
    if missing != ["CIITA"]:
        raise ValueError("Only CIITA should lack eligible targets.")
    # The missing test enters the adjustment at 1 and has no reported P value.
    order = sorted(rows, key=lambda row: float(row["p"] or 1))
    largest = 0.0
    for j, row in enumerate(order):
        adjusted = min(1.0, (len(rows) - j) * float(row["p"] or 1))
        largest = max(largest, adjusted)
        if row["p"]:
            if not math.isclose(float(row["holm_across_three"]), largest, rel_tol=1e-12):
                raise ValueError("Holm P mismatch for " + row["tf"])
            print(row["tf"], largest)
        else:
            if row["holm_across_three"]:
                raise ValueError("A non-estimable test should have no reported adjusted P value.")
            print(row["tf"], "not estimable")

if __name__ == "__main__":
    verify(Path(__file__).resolve().parents[1])
