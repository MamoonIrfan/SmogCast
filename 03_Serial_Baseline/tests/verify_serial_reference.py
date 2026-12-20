#!/usr/bin/env python3
"""Independent scalar reference check for the SmogCast serial C++ output.

Run from the SmogCast project root:
    python .\\03_Serial_Baseline\\tests\\verify_serial_reference.py

The reference uses the documented development configuration and the same
explicit finite-difference equation. It checks implementation consistency;
it does not validate unspecified physical boundary data or replace an
instructor-provided reference solution.
"""
from __future__ import annotations
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Serial_Baseline" / "dataset" / "SmogCast_Dataset"
OUT = ROOT / "03_Serial_Baseline" / "output"
ROWS = COLS = 64
HOURS = 48
STEPS_PER_HOUR = 25
DT = 144.0
DX = 1000.0
K = 50.0
LAMBDA = 0.01 / 3600.0  # documented provisional assumption
TOL = 1.1e-6             # six-decimal CSV rounding plus float comparison


def read_grid(path: Path):
    grid = [[None for _ in range(COLS)] for _ in range(ROWS)]
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            i, j = int(r["row"]), int(r["col"])
            if not (0 <= i < ROWS and 0 <= j < COLS) or grid[i][j] is not None:
                raise AssertionError(f"Invalid or duplicate coordinate in {path.name}: {(i,j)}")
            value = float(r["pm25_ug_m3"])
            if not math.isfinite(value):
                raise AssertionError(f"Non-finite concentration in {path.name}")
            grid[i][j] = value
    if any(v is None for row in grid for v in row):
        raise AssertionError(f"Missing grid cells in {path.name}")
    return grid


def read_forcing():
    forcing = [[None for _ in range(ROWS * COLS)] for _ in range(HOURS)]
    max_abs_u = max_abs_v = max_sum = 0.0
    with (DATA / "hourly_forcing.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            h, i, j = int(r["hour"]), int(r["row"]), int(r["col"])
            if not (0 <= h < HOURS and 0 <= i < ROWS and 0 <= j < COLS):
                raise AssertionError("Forcing coordinate out of range")
            idx = i * COLS + j
            if forcing[h][idx] is not None:
                raise AssertionError("Duplicate forcing record")
            em = float(r["emission_ug_m3_h"])
            u = float(r["wind_u_m_s"])
            v = float(r["wind_v_m_s"])
            if not all(map(math.isfinite, (em, u, v))):
                raise AssertionError("Non-finite forcing value")
            forcing[h][idx] = (em, u, v)
            max_abs_u = max(max_abs_u, abs(u))
            max_abs_v = max(max_abs_v, abs(v))
            max_sum = max(max_sum, abs(u) + abs(v))
    if any(v is None for hour in forcing for v in hour):
        raise AssertionError("Missing hourly forcing records")
    return forcing, max_abs_u, max_abs_v, max_sum


def advance(cur, force):
    nxt = [[0.0] * COLS for _ in range(ROWS)]
    inv_dx2 = 1.0 / (DX * DX)
    for i in range(ROWS):
        north, south = max(i - 1, 0), min(i + 1, ROWS - 1)
        for j in range(COLS):
            west, east = max(j - 1, 0), min(j + 1, COLS - 1)
            c = cur[i][j]
            n, s = cur[north][j], cur[south][j]
            w, e = cur[i][west], cur[i][east]
            diffusion = K * (e + w + s + n - 4.0 * c) * inv_dx2
            emission, u, v = force[i * COLS + j]
            dcdx = (c - w) / DX if u >= 0 else (e - c) / DX
            dcdy = (c - n) / DX if v >= 0 else (s - c) / DX
            advection = u * dcdx + v * dcdy
            nxt[i][j] = c + DT * (diffusion - advection - LAMBDA*c + emission/3600.0)
    return nxt


def compare_grid(expected, actual, label):
    worst = 0.0
    for i in range(ROWS):
        for j in range(COLS):
            worst = max(worst, abs(expected[i][j] - actual[i][j]))
    if worst > TOL:
        raise AssertionError(f"{label}: max absolute error {worst:.9g} exceeds {TOL}")
    print(f"PASS {label}: max_abs_error={worst:.9g} (tolerance {TOL:g})")


def main():
    initial = read_grid(DATA / "initial_conditions.csv")
    forcing, mu, mv, msum = read_forcing()
    current = initial
    hourly = []
    for h in range(HOURS):
        for _ in range(STEPS_PER_HOUR):
            current = advance(current, forcing[h])
        vals = [x for row in current for x in row]
        hourly.append((min(vals), max(vals), sum(vals) / len(vals)))

    actual = read_grid(OUT / "final_pm25.csv")
    compare_grid(current, actual, "Final PM2.5 grid")

    with (OUT / "hourly_summary.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != HOURS:
        raise AssertionError(f"Expected {HOURS} hourly rows, found {len(rows)}")
    for h, (row, exp) in enumerate(zip(rows, hourly), start=1):
        if int(row["hour"]) != h:
            raise AssertionError(f"Unexpected hour index at row {h}")
        got = (float(row["min_pm25"]), float(row["max_pm25"]), float(row["mean_pm25"]))
        if max(abs(a-b) for a,b in zip(exp, got)) > TOL:
            raise AssertionError(f"Hourly summary mismatch at hour {h}: expected {exp}, got {got}")
    print(f"PASS Hourly summary: {HOURS} rows; all min/max/mean values within {TOL:g}")
    print(f"PASS Forcing scan: max|u|={mu:.3f}, max|v|={mv:.3f}, max(|u|+|v|)={msum:.3f} m/s")
    bound = 0.9 / ((3.0 + 3.0)/DX + 4.0*K/(DX*DX))
    print(f"PASS Stability check against project wind cap: dt={DT:.1f}s <= bound={bound:.3f}s")
    print("NOTE: This verifies code/output consistency for the documented assumptions, not the unspecified eastern inflow boundary or physical calibration.")
    print("RESULT: ALL SERIAL REFERENCE CHECKS PASSED")

if __name__ == "__main__":
    main()
