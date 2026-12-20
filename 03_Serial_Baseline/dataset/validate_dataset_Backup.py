
import csv
import json
from pathlib import Path

# Get dataset directory relative to this script
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "SmogCast_Dataset"

initial_file = DATA_DIR / "initial_conditions.csv"
forcing_file = DATA_DIR / "hourly_forcing.csv"
metadata_file = DATA_DIR / "metadata.json"

print("=" * 50)
print("       SMOGCAST DATASET VALIDATION")
print("=" * 50)

# Check files
for file in [initial_file, forcing_file, metadata_file]:
    if not file.exists():
        raise FileNotFoundError(f"Missing file: {file.name}")

# Load metadata
with open(metadata_file, "r") as f:
    metadata = json.load(f)

rows = metadata["rows"]
cols = metadata["columns"]
hours = metadata["simulation_hours"]

# Validate initial conditions
with open(initial_file, "r", newline="") as f:
    initial_data = list(csv.DictReader(f))

# Validate hourly forcing
with open(forcing_file, "r", newline="") as f:
    forcing_data = list(csv.DictReader(f))

expected_initial = rows * cols
expected_forcing = hours * rows * cols

print("\n1. FILE VALIDATION")
print("All three files exist: PASS")

print("\n2. INITIAL CONDITIONS")
print("Expected records:", expected_initial)
print("Actual records:", len(initial_data))

initial_coordinates = {
    (int(r["row"]), int(r["col"]))
    for r in initial_data
}

print("Unique coordinates:", len(initial_coordinates))

initial_valid = (
    len(initial_data) == expected_initial
    and len(initial_coordinates) == expected_initial
    and all(
        0 <= int(r["row"]) < rows
        and 0 <= int(r["col"]) < cols
        for r in initial_data
    )
)

print("Initial conditions:", "PASS" if initial_valid else "FAIL")

print("\n3. HOURLY FORCING")
print("Expected records:", expected_forcing)
print("Actual records:", len(forcing_data))

forcing_coordinates = {
    (int(r["hour"]), int(r["row"]), int(r["col"]))
    for r in forcing_data
}

print("Unique records:", len(forcing_coordinates))

forcing_valid = (
    len(forcing_data) == expected_forcing
    and len(forcing_coordinates) == expected_forcing
    and all(
        0 <= int(r["hour"]) < hours
        and 0 <= int(r["row"]) < rows
        and 0 <= int(r["col"]) < cols
        for r in forcing_data
    )
)

print("Hourly forcing:", "PASS" if forcing_valid else "FAIL")

print("\n4. METADATA")
print("Grid:", rows, "x", cols)
print("Forecast hours:", hours)
print("Random seed:", metadata["random_seed"])
print("Dataset type:", metadata["dataset_type"])

metadata_valid = (
    rows == 64
    and cols == 64
    and hours == 48
    and metadata["random_seed"] == 42
    and metadata["dataset_type"] == "Synthetic"
)

print("Metadata:", "PASS" if metadata_valid else "FAIL")

print("\n" + "=" * 50)

if initial_valid and forcing_valid and metadata_valid:
    print("FINAL RESULT: ALL VALIDATION CHECKS PASSED")
else:
    print("FINAL RESULT: VALIDATION FAILED")

print("=" * 50)
