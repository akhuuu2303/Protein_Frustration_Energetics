"""Check consistency of selected archived result tables using the standard library."""

import csv
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "results"


def rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check(actual, expected, tolerance=0.0005):
    assert isclose(float(actual), expected, abs_tol=tolerance), (actual, expected)


terms = {r[""]: float(r["mean"]) for r in rows("terms.csv") if r["group"] == "all"}
check(terms["full"], 0.164818)
check(terms["electro_shape"], 0.164321)
check(
    sum(terms[t + "_contrib"] for t in ("direct", "protein", "water", "electro")),
    terms["full"],
    1e-10,
)
placement = next(r for r in rows("placement.csv") if r["group"] == "all" and r[""] == "gap")
check(placement["mean"], 0.522374)
assert int(placement["n"]) == 221
summary = {r["metric"]: r for r in rows("summary2.csv") if r["sample"] == "all"}
check(summary["raw_r"]["estimate"], 0.651612)
assert int(summary["raw_r"]["grids"]) == 273
check(summary["M0_rmse"]["estimate"], 0.331977)
check(summary["M2_rmse"]["estimate"], 0.304864)
check(summary["M2_r"]["estimate"], 0.636733)
primary = next(r for r in rows("metrics2c.csv") if r["test"] == "primary")
check(primary["base"], 4.948141)
check(primary["plus"], 5.106758)
check(primary["gain"], float(primary["base"]) - float(primary["plus"]), 1e-10)
print("Archived headline result checks passed.")
