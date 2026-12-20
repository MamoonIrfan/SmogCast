import argparse
import csv
import json
import math
import os
import random

HOURS = 48
SEED = 42
BUFFER_SIZE = 1024 * 1024
CHUNK_ROWS = 8192
MAX_WIND_COMPONENT_M_S = 3.0


def gaussian(x, y, cx, cy, spread):
    d2 = (x - cx) ** 2 + (y - cy) ** 2
    return math.exp(-d2 / (2.0 * spread ** 2))


def write_chunk(file_handle, lines):
    if lines:
        file_handle.write("\n".join(lines))
        file_handle.write("\n")
        lines.clear()


def generate(rows, cols, output_dir, seed):
    rng = random.Random(seed)
    os.makedirs(output_dir, exist_ok=True)

    # Scale the reference spatial pattern from the 64x64 guide.
    sx, sy = rows / 64.0, cols / 64.0

    initial_hotspots = [
        (15 * sx, 18 * sy, 90, 7 * sx),
        (45 * sx, 20 * sy, 75, 9 * sx),
        (30 * sx, 48 * sy, 110, 8 * sx),
        (52 * sx, 50 * sy, 65, 6 * sx),
    ]

    emission_hotspots = [
        (15 * sx, 18 * sy, 8, 8 * sx),
        (45 * sx, 20 * sy, 7, 10 * sx),
        (30 * sx, 48 * sy, 9, 9 * sx),
    ]

    # Precompute spatial terms once. The original version recalculated these
    # Gaussian and trigonometric values for every hour (48 times per cell).
    row_sin = [math.sin(i / (10 * sx)) for i in range(rows)]
    col_cos = [math.cos(j / (12 * sy)) for j in range(cols)]
    wind_row_sin = [math.sin(i / (10 * sx)) for i in range(rows)]
    wind_col_cos = [math.cos(j / (10 * sy)) for j in range(cols)]

    initial_path = os.path.join(output_dir, "initial_conditions.csv")
    with open(initial_path, "w", newline="", encoding="utf-8", buffering=BUFFER_SIZE) as f:
        lines = ["row,col,pm25_ug_m3"]
        for i in range(rows):
            for j in range(cols):
                pm25 = 35.0 + 8 * row_sin[i] + 6 * col_cos[j]
                for hx, hy, intensity, spread in initial_hotspots:
                    pm25 += intensity * gaussian(i, j, hx, hy, spread)
                pm25 = max(5.0, pm25 + rng.uniform(-2, 2))
                lines.append(f"{i},{j},{round(pm25, 3)}")
                if len(lines) >= CHUNK_ROWS:
                    write_chunk(f, lines)
        write_chunk(f, lines)

    # Precompute the time-independent emission contribution for each cell.
    emission_base = [[0.0] * cols for _ in range(rows)]
    for i in range(rows):
        for j in range(cols):
            value = 2.0
            for hx, hy, intensity, spread in emission_hotspots:
                value += intensity * gaussian(i, j, hx, hy, spread)
            emission_base[i][j] = value

    forcing_path = os.path.join(output_dir, "hourly_forcing.csv")
    with open(forcing_path, "w", newline="", encoding="utf-8", buffering=BUFFER_SIZE) as f:
        lines = [
            "hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,"
            "temperature_c,relative_humidity_pct"
        ]

        for hour in range(HOURS):
            phase = 2 * math.pi * (hour - 8) / 24
            temperature = 27 + 7 * math.sin(phase)
            humidity = 60 - 15 * math.sin(phase)
            traffic = (
                0.5
                + 0.8 * math.exp(-((hour - 8) ** 2) / 12)
                + 0.9 * math.exp(-((hour - 18) ** 2) / 15)
            )
            hour_sin = math.sin(hour / 6)
            hour_cos = math.cos(hour / 8)

            for i in range(rows):
                row_emissions = emission_base[i]
                row_wind_u = 2.5 + 0.5 * hour_sin + 0.2 * wind_row_sin[i]
                for j in range(cols):
                    emission = row_emissions[j] * traffic + rng.uniform(0, 0.5)
                    wind_u_raw = row_wind_u + rng.uniform(-0.2, 0.2)
                    wind_v_raw = 1.0 + 0.4 * hour_cos + rng.uniform(-0.2, 0.2) + 0.2 * wind_col_cos[j]
                    # Enforce the project-specified component-wise wind limit.
                    wind_u = max(-MAX_WIND_COMPONENT_M_S, min(MAX_WIND_COMPONENT_M_S, wind_u_raw))
                    wind_v = max(-MAX_WIND_COMPONENT_M_S, min(MAX_WIND_COMPONENT_M_S, wind_v_raw))

                    lines.append(
                        f"{hour},{i},{j},{round(emission, 3)},"
                        f"{round(wind_u, 3)},{round(wind_v, 3)},"
                        f"{round(temperature, 2)},{round(humidity, 2)}"
                    )
                    if len(lines) >= CHUNK_ROWS:
                        write_chunk(f, lines)

        write_chunk(f, lines)

    metadata = {
        "project": "SmogCast",
        "dataset_type": "Synthetic",
        "location_reference": "Lahore-inspired grid",
        "rows": rows,
        "columns": cols,
        "simulation_hours": HOURS,
        "time_step_hours": 1,
        "random_seed": seed,
        "initial_conditions": {
            "file": "initial_conditions.csv",
            "variable": "PM2.5",
            "unit": "micrograms_per_cubic_meter",
        },
        "hourly_inputs": {
            "file": "hourly_forcing.csv",
            "emission_unit": "micrograms_per_cubic_meter_per_hour",
            "wind_unit": "meters_per_second",
            "temperature_unit": "degrees_Celsius",
            "humidity_unit": "percent",
        },
        "note": "Synthetic teaching/performance data; not measured Lahore observations.",
        "generation": {
            "method": "Spatial Gaussian and trigonometric terms precomputed; wind components clipped to the project limit.",
            "max_abs_wind_component_m_s": MAX_WIND_COMPONENT_M_S,
            "expected_initial_records": rows * cols,
            "expected_forcing_records": HOURS * rows * cols,
        },
    }

    with open(os.path.join(output_dir, "metadata.json"), "w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=4)

    print(f"Generated {rows}x{cols} dataset in: {output_dir}")
    print(f"Initial records: {rows * cols:,}")
    print(f"Forcing records: {HOURS * rows * cols:,}")


def main():
    parser = argparse.ArgumentParser(description="Generate a SmogCast synthetic dataset.")
    parser.add_argument("--tier", choices=["S", "M"], required=True)
    parser.add_argument(
        "--output-root",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "SmogCast_Datasets"),
    )
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()

    if args.tier == "S":
        rows, cols = 120, 120
    else:
        rows, cols = 480, 480

    output_dir = os.path.join(args.output_root, args.tier)
    generate(rows, cols, output_dir, args.seed)


if __name__ == "__main__":
    main()
