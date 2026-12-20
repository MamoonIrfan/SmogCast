import argparse
import csv
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
EXPECTED_HOURS = 48
EXPECTED_SEED = 42
INITIAL_HEADER = ["row", "col", "pm25_ug_m3"]
FORCING_HEADER = [
    "hour", "row", "col", "emission_ug_m3_h",
    "wind_u_m_s", "wind_v_m_s", "temperature_c",
    "relative_humidity_pct",
]


def dataset_path(tier):
    if tier == "dev":
        return BASE_DIR / "SmogCast_Dataset"
    return BASE_DIR / "SmogCast_Datasets" / tier


def validate_initial(path, rows, cols):
    expected = rows * cols
    count = 0
    valid = True
    errors = []

    with path.open("r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != INITIAL_HEADER:
            return False, 0, ["Unexpected initial_conditions.csv header"]

        for record in reader:
            count += 1
            try:
                r = int(record["row"])
                c = int(record["col"])
                float(record["pm25_ug_m3"])
                if not (0 <= r < rows and 0 <= c < cols):
                    valid = False
                    if len(errors) < 5:
                        errors.append(f"Out-of-range initial coordinate at record {count}")
                # The generator writes coordinates in row-major order.
                expected_r = (count - 1) // cols
                expected_c = (count - 1) % cols
                if (r, c) != (expected_r, expected_c):
                    valid = False
                    if len(errors) < 5:
                        errors.append(
                            f"Unexpected coordinate at record {count}: "
                            f"({r},{c}), expected ({expected_r},{expected_c})"
                        )
            except (ValueError, TypeError, KeyError):
                valid = False
                if len(errors) < 5:
                    errors.append(f"Invalid value at initial record {count}")

    if count != expected:
        valid = False
        errors.append(f"Record count is {count:,}; expected {expected:,}")
    return valid, count, errors


def validate_forcing(path, rows, cols, hours):
    expected = hours * rows * cols
    count = 0
    valid = True
    errors = []

    with path.open("r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != FORCING_HEADER:
            return False, 0, ["Unexpected hourly_forcing.csv header"]

        for record in reader:
            count += 1
            try:
                hour = int(record["hour"])
                r = int(record["row"])
                c = int(record["col"])
                for key in (
                    "emission_ug_m3_h", "wind_u_m_s", "wind_v_m_s",
                    "temperature_c", "relative_humidity_pct",
                ):
                    float(record[key])

                if not (0 <= hour < hours and 0 <= r < rows and 0 <= c < cols):
                    valid = False
                    if len(errors) < 5:
                        errors.append(f"Out-of-range forcing coordinate at record {count}")

                # Check the expected hour/row/column sequence without keeping
                # millions of coordinate tuples in memory.
                index = count - 1
                expected_hour = index // (rows * cols)
                within_hour = index % (rows * cols)
                expected_r = within_hour // cols
                expected_c = within_hour % cols
                if (hour, r, c) != (expected_hour, expected_r, expected_c):
                    valid = False
                    if len(errors) < 5:
                        errors.append(
                            f"Unexpected coordinate at record {count}: "
                            f"({hour},{r},{c}), expected "
                            f"({expected_hour},{expected_r},{expected_c})"
                        )
            except (ValueError, TypeError, KeyError):
                valid = False
                if len(errors) < 5:
                    errors.append(f"Invalid value at forcing record {count}")

    if count != expected:
        valid = False
        errors.append(f"Record count is {count:,}; expected {expected:,}")
    return valid, count, errors


def validate_tier(tier):
    folder = dataset_path(tier)
    initial_file = folder / "initial_conditions.csv"
    forcing_file = folder / "hourly_forcing.csv"
    metadata_file = folder / "metadata.json"

    print("\n" + "=" * 62)
    print(f"SMOGCAST DATASET VALIDATION — {tier.upper()}")
    print("=" * 62)

    missing = [p.name for p in (initial_file, forcing_file, metadata_file) if not p.is_file()]
    if missing:
        print("FILE VALIDATION: FAIL")
        print("Missing:", ", ".join(missing))
        return False

    print("\n1. FILE VALIDATION")
    print("All three files exist: PASS")

    try:
        with metadata_file.open("r", encoding="utf-8") as f:
            metadata = json.load(f)
    except (OSError, json.JSONDecodeError) as exc:
        print("METADATA: FAIL —", exc)
        return False

    try:
        rows = int(metadata["rows"])
        cols = int(metadata["columns"])
        hours = int(metadata["simulation_hours"])
        seed = int(metadata["random_seed"])
        dataset_type = metadata["dataset_type"]
    except (KeyError, TypeError, ValueError) as exc:
        print("METADATA: FAIL — missing/invalid field:", exc)
        return False

    print("\n2. INITIAL CONDITIONS")
    initial_valid, initial_count, initial_errors = validate_initial(initial_file, rows, cols)
    print(f"Expected records: {rows * cols:,}")
    print(f"Actual records:   {initial_count:,}")
    print("Initial conditions:", "PASS" if initial_valid else "FAIL")
    for error in initial_errors:
        print("  -", error)

    print("\n3. HOURLY FORCING")
    forcing_valid, forcing_count, forcing_errors = validate_forcing(
        forcing_file, rows, cols, hours
    )
    print(f"Expected records: {hours * rows * cols:,}")
    print(f"Actual records:   {forcing_count:,}")
    print("Hourly forcing:", "PASS" if forcing_valid else "FAIL")
    for error in forcing_errors:
        print("  -", error)

    expected_dimensions = {
        "dev": (64, 64),
        "S": (120, 120),
        "M": (480, 480),
    }
    expected_rows, expected_cols = expected_dimensions[tier]
    metadata_valid = (
        rows == expected_rows
        and cols == expected_cols
        and hours == EXPECTED_HOURS
        and seed == EXPECTED_SEED
        and dataset_type == "Synthetic"
    )

    print("\n4. METADATA")
    print(f"Grid: {rows} x {cols}")
    print(f"Forecast hours: {hours}")
    print(f"Random seed: {seed}")
    print(f"Dataset type: {dataset_type}")
    print("Metadata:", "PASS" if metadata_valid else "FAIL")

    if not metadata_valid:
        print(
            f"  - Expected {expected_rows}x{expected_cols}, "
            f"{EXPECTED_HOURS} hours, seed {EXPECTED_SEED}, Synthetic"
        )

    passed = initial_valid and forcing_valid and metadata_valid
    print("\n" + "=" * 62)
    print(f"FINAL RESULT ({tier.upper()}):", "ALL CHECKS PASSED" if passed else "VALIDATION FAILED")
    print("=" * 62)
    return passed


def main():
    parser = argparse.ArgumentParser(
        description="Validate SmogCast dev, S-tier, and M-tier datasets."
    )
    parser.add_argument(
        "--tier",
        choices=["dev", "S", "M", "all"],
        default="all",
        help="Dataset to validate (default: all)",
    )
    args = parser.parse_args()

    tiers = ["dev", "S", "M"] if args.tier == "all" else [args.tier]
    results = [(tier, validate_tier(tier)) for tier in tiers]

    print("\nVALIDATION SUMMARY")
    for tier, passed in results:
        print(f"{tier:>4}: {'PASS' if passed else 'FAIL'}")

    if not all(passed for _, passed in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
