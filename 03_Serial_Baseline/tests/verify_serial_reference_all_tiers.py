#!/usr/bin/env python3
"""Independent NumPy reference verification for SmogCast dev, S and M tiers.

Run from the SmogCast project root:
    python .\03_Serial_Baseline\tests\verify_serial_reference_all_tiers.py

This checks consistency with the documented finite-difference assumptions.
It does not establish physical calibration or verify an unspecified eastern
boundary-inflow model.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np

ROOT = Path.cwd()
DATA_ROOT = ROOT / "03_Serial_Baseline" / "dataset"
OUTPUT_ROOT = ROOT / "03_Serial_Baseline" / "output"

HOURS = 48
K = 50.0
LAMBDA = 0.01 / 3600.0
TOL = 1.1e-6

TIERS = {
    "dev": {
        "rows": 64, "cols": 64, "dx": 1000.0,
        "dt": 144.0, "steps_per_hour": 25,
        "data": DATA_ROOT / "SmogCast_Dataset",
    },
    "S": {
        "rows": 120, "cols": 120, "dx": 1000.0,
        "dt": 144.0, "steps_per_hour": 25,
        "data": DATA_ROOT / "SmogCast_Datasets" / "S",
    },
    "M": {
        "rows": 480, "cols": 480, "dx": 250.0,
        "dt": 172800.0 / 5232.0, "steps_per_hour": 109,
        "data": DATA_ROOT / "SmogCast_Datasets" / "M",
    },
}


def read_initial(path: Path, rows: int, cols: int) -> np.ndarray:
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    if data.shape != (rows * cols, 3):
        raise AssertionError(
            f"{path}: expected {(rows * cols, 3)} records/columns, got {data.shape}"
        )
    grid = np.empty((rows, cols), dtype=np.float64)
    rr = data[:, 0].astype(np.int64)
    cc = data[:, 1].astype(np.int64)
    if (np.any(rr < 0) or np.any(rr >= rows) or
            np.any(cc < 0) or np.any(cc >= cols)):
        raise AssertionError(f"{path}: coordinates out of range")
    if np.unique(rr * cols + cc).size != rows * cols:
        raise AssertionError(f"{path}: duplicate or missing coordinates")
    grid[rr, cc] = data[:, 2]
    if not np.isfinite(grid).all():
        raise AssertionError(f"{path}: non-finite initial values")
    return grid


def read_forcing(path: Path, rows: int, cols: int):
    # The generator writes rows in hour,row,col order. Verify this ordering
    # and exact count while loading the numeric columns efficiently.
    expected = HOURS * rows * cols
    data = np.loadtxt(path, delimiter=",", skiprows=1, usecols=range(8))
    if data.shape != (expected, 8):
        raise AssertionError(
            f"{path}: expected {expected} forcing records, got {data.shape}"
        )
    if not np.isfinite(data).all():
        raise AssertionError(f"{path}: non-finite forcing values")

    h = data[:, 0].astype(np.int64)
    r = data[:, 1].astype(np.int64)
    c = data[:, 2].astype(np.int64)
    if (np.any(h < 0) or np.any(h >= HOURS) or
            np.any(r < 0) or np.any(r >= rows) or
            np.any(c < 0) or np.any(c >= cols)):
        raise AssertionError(f"{path}: forcing coordinates out of range")

    expected_h = np.repeat(np.arange(HOURS), rows * cols)
    expected_r = np.tile(np.repeat(np.arange(rows), cols), HOURS)
    expected_c = np.tile(np.arange(cols), HOURS * rows)
    if not (np.array_equal(h, expected_h) and
            np.array_equal(r, expected_r) and
            np.array_equal(c, expected_c)):
        raise AssertionError(
            f"{path}: records are not in the required hour,row,col order"
        )

    fields = data[:, 3:].reshape(HOURS, rows, cols, 5)
    emission = fields[..., 0]
    u = fields[..., 1]
    v = fields[..., 2]
    max_abs_u = float(np.max(np.abs(u)))
    max_abs_v = float(np.max(np.abs(v)))
    max_sum = float(np.max(np.abs(u) + np.abs(v)))
    return emission, u, v, max_abs_u, max_abs_v, max_sum


def advance(cur, emission, u, v, dx: float, dt: float):
    # Clamped neighbours implement the current zero-gradient boundary.
    north = np.concatenate((cur[:1, :], cur[:-1, :]), axis=0)
    south = np.concatenate((cur[1:, :], cur[-1:, :]), axis=0)
    west = np.concatenate((cur[:, :1], cur[:, :-1]), axis=1)
    east = np.concatenate((cur[:, 1:], cur[:, -1:]), axis=1)

    diffusion = K * (east + west + south + north - 4.0 * cur) / (dx * dx)
    dcdx = np.where(u >= 0.0, (cur - west) / dx, (east - cur) / dx)
    dcdy = np.where(v >= 0.0, (cur - north) / dx, (south - cur) / dx)
    advection = u * dcdx + v * dcdy
    return cur + dt * (diffusion - advection - LAMBDA * cur + emission / 3600.0)


def read_actual_grid(path: Path, rows: int, cols: int) -> np.ndarray:
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    if data.shape != (rows * cols, 3):
        raise AssertionError(f"{path}: unexpected final-grid shape {data.shape}")
    rr = data[:, 0].astype(np.int64)
    cc = data[:, 1].astype(np.int64)
    if not (np.array_equal(rr, np.repeat(np.arange(rows), cols)) and
            np.array_equal(cc, np.tile(np.arange(cols), rows))):
        raise AssertionError(f"{path}: final-grid coordinates/order incorrect")
    values = data[:, 2].reshape(rows, cols)
    if not np.isfinite(values).all():
        raise AssertionError(f"{path}: non-finite final PM2.5 values")
    return values


def verify_tier(name: str, cfg: dict):
    rows, cols = cfg["rows"], cfg["cols"]
    data_dir = cfg["data"]
    out_dir = OUTPUT_ROOT / name

    print(f"\n===== VERIFYING {name} TIER ({rows}x{cols}) =====")
    current = read_initial(data_dir / "initial_conditions.csv", rows, cols)
    emission, u, v, mu, mv, msum = read_forcing(
        data_dir / "hourly_forcing.csv", rows, cols
    )

    hourly_expected = []
    for hour in range(HOURS):
        for _ in range(cfg["steps_per_hour"]):
            current = advance(
                current, emission[hour], u[hour], v[hour],
                cfg["dx"], cfg["dt"]
            )
        hourly_expected.append((
            float(np.min(current)),
            float(np.max(current)),
            float(np.mean(current)),
        ))

    actual = read_actual_grid(out_dir / "final_pm25.csv", rows, cols)
    max_error = float(np.max(np.abs(current - actual)))
    print(
        f"Final PM2.5 grid max_abs_error={max_error:.9g} "
        f"(tolerance {TOL:g})"
    )
    if max_error > TOL:
        raise AssertionError(f"{name}: final grid mismatch")

    with (out_dir / "hourly_summary.csv").open(newline="") as f:
        summary = list(csv.DictReader(f))
    if len(summary) != HOURS:
        raise AssertionError(f"{name}: expected {HOURS} hourly summary rows")

    worst_summary_error = 0.0
    for hour, (row, expected) in enumerate(zip(summary, hourly_expected), 1):
        if int(row["hour"]) != hour:
            raise AssertionError(f"{name}: incorrect hour index at row {hour}")
        actual_stats = (
            float(row["min_pm25"]),
            float(row["max_pm25"]),
            float(row["mean_pm25"]),
        )
        error = max(abs(a - b) for a, b in zip(expected, actual_stats))
        worst_summary_error = max(worst_summary_error, error)
    print(
        f"Hourly summary max_abs_error={worst_summary_error:.9g} "
        f"(tolerance {TOL:g})"
    )
    if worst_summary_error > TOL:
        raise AssertionError(f"{name}: hourly summary mismatch")

    bound = 0.9 / (
        (3.0 + 3.0) / cfg["dx"] + 4.0 * K / (cfg["dx"] ** 2)
    )
    print(
        f"Forcing maxima: |u|={mu:.3f}, |v|={mv:.3f}, "
        f"|u|+|v|={msum:.3f} m/s"
    )
    print(
        f"Stability using project wind cap: dt={cfg['dt']:.6f}s, "
        f"bound={bound:.6f}s, pass={cfg['dt'] <= bound}"
    )
    if cfg["dt"] > bound:
        raise AssertionError(f"{name}: configured time step exceeds stability bound")
    if mu > 3.0 or mv > 3.0:
        print("WARNING: generated wind exceeds the stated 3 m/s component cap.")

    print(f"PASS: {name} reference comparison")
    return max_error, worst_summary_error


def main():
    failures = []
    for name, cfg in TIERS.items():
        try:
            verify_tier(name, cfg)
        except Exception as exc:
            failures.append((name, str(exc)))
            print(f"FAIL: {name}: {exc}")

    print("\n===== VERIFICATION RESULT =====")
    if failures:
        for name, message in failures:
            print(f"{name}: {message}")
        raise SystemExit(1)
    print("ALL THREE TIERS PASSED THE INDEPENDENT NUMERICAL REFERENCE CHECK.")


if __name__ == "__main__":
    main()
 
