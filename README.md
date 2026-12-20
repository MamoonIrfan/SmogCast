# SmogCast – Parallel PM2.5 Forecasting System

**Course:** CC425 – Parallel and Distributed Computing  
**Semester:** Fall 2026  
**Project:** SmogCast – PM2.5 Forecasting  
**Current phase:** Phase 1 – Analyze and Establish the Baseline  
**Primary implementation language:** C++17

## 1. Project overview

SmogCast is a parallel and distributed computing project that models PM2.5 movement and dispersion over a two-dimensional region inspired by Lahore. The simulation uses advection, diffusion, emissions and first-order decay over a 48-hour forecast period.

The serial implementation establishes a correctness reference for later parallel implementations. The current serial code supports three configurations: DEV (64 x 64), S (120 x 120) and M (480 x 480). DEV is an initial development configuration; S and M are the project tiers used for the expanded baseline.

**Dataset note:** All currently generated inputs are synthetic and Lahore-inspired. They are not measured or physically calibrated Lahore air-quality observations.

## 2. Project objectives

1. Model PM2.5 transport and dispersion on a two-dimensional grid.
2. Implement a sequential C++ baseline using a five-point diffusion stencil and first-order upwind advection.
3. Establish a correctness reference for later parallel versions.
4. Analyze data dependencies and design grid decomposition.
5. Characterize serial execution and compare configurations.
6. Develop and evaluate parallel implementations in later phases.
7. Compare parallel outputs with the serial reference and study speedup, efficiency and scalability.

## 3. Model summary

The numerical model is based on:

\[
\frac{\partial C}{\partial t}+u\frac{\partial C}{\partial x}+v\frac{\partial C}{\partial y}
=K\nabla^2C-\lambda C+S(x,y,t)
\]

The serial code uses a five-point diffusion stencil, first-order upwind advection and double buffering. The diffusion coefficient is \(K=50\ \mathrm{m^2/s}\). The decay coefficient \(0.01\) per hour is a provisional modelling assumption.

## 4. Repository structure

```text
SmogCast/
├── README.md
├── 01_Problem_Analysis.pdf
├── 02_Decomposition_Design.pdf
├── 03_Serial_Baseline/
│   ├── README.md
│   ├── VERIFICATION_RESULTS.txt
│   ├── src/
│   │   ├── serial.cpp
│   │   └── serial_backup.cpp
│   ├── dataset/
│   │   ├── generate_smogcast_dataset.py
│   │   ├── generate_smogcast_tier_datasets.py
│   │   ├── validate_dataset.py
│   │   ├── SmogCast_Dataset/
│   │   └── SmogCast_Datasets/
│   │       ├── S/
│   │       └── M/
│   ├── tests/
│   │   ├── verify_serial_reference.py
│   │   └── verify_serial_reference_all_tiers.py
│   └── output/
│       ├── dev/
│       ├── S/
│       └── M/
├── 04_Baseline_Performance_A1.4.pdf
└── Contribution_Log_SmogCast.pdf
```

Backup files may be retained locally. The exact set of files committed to a shared repository can be decided during repository preparation. Large generated datasets should not be pushed blindly; see Section 9.

## 5. Phase 1 deliverables

| Activity | Deliverable | Purpose |
|---|---|---|
| A1.1 – Problem Analysis | `01_Problem_Analysis.pdf` | Problem, requirements, constraints and acceptance criteria |
| A1.2 – Decomposition Design | `02_Decomposition_Design.pdf` | Data dependencies, decomposition and parallel strategy |
| A1.3 – Serial Baseline | `03_Serial_Baseline/` | Serial implementation, datasets, outputs and numerical verification |
| A1.4 – Baseline Performance | `04_Baseline_Performance_A1.4.pdf` | Benchmark methodology, measurements, work/memory model and theoretical analysis |
| Contribution Log | `Contribution_Log_SmogCast.pdf` | Actual work completed by each member |

## 6. Build and run the serial baseline

Open PowerShell at the SmogCast project root.

### Requirements

- GCC with C++17 support (tested with GCC 15.2.0 through MSYS2 UCRT64).
- Python 3 for dataset generation and reference verification.
- NumPy for the all-tier reference verification script.

### Compile

```powershell
g++ -std=c++17 -O2 -Wall -Wextra .\03_Serial_Baseline\src\serial.cpp -o .\03_Serial_Baseline\serial.exe
```

### Run

```powershell
.\03_Serial_Baseline\serial.exe dev
.\03_Serial_Baseline\serial.exe S
.\03_Serial_Baseline\serial.exe M
```

The executable requires one tier argument: `dev`, `S` or `M`. Run it from the project root so the relative dataset and output paths resolve.

## 7. Dataset configurations

| Tier | Grid | Grid spacing | Steps/hour | Total steps | Initial records | Forcing records |
|---|---:|---:|---:|---:|---:|---:|
| DEV | 64 x 64 | 1,000 m (development assumption) | 25 | 1,200 | 4,096 | 196,608 |
| S | 120 x 120 | 1,000 m | 25 | 1,200 | 14,400 | 691,200 |
| M | 480 x 480 | 250 m | 109 | 5,232 | 230,400 | 11,059,200 |

The original DEV dataset is stored in `03_Serial_Baseline/dataset/SmogCast_Dataset/`. S and M datasets are stored in `03_Serial_Baseline/dataset/SmogCast_Datasets/S/` and `M/`.

### Regenerate S and M datasets

```powershell
python .\03_Serial_Baseline\dataset\generate_smogcast_tier_datasets.py --tier S
python .\03_Serial_Baseline\dataset\generate_smogcast_tier_datasets.py --tier M
```

The tier generator uses seed 42 by default and clips each wind component to ±3.0 m/s. The existing DEV dataset was generated using the earlier DEV generator and has not been regenerated by the tier generator.

## 8. Verification and current status

Run the independent all-tier reference checker from the project root:

```powershell
python .\03_Serial_Baseline\tests\verify_serial_reference_all_tiers.py
```

Latest recorded reference comparison:

| Tier | Final-grid max absolute error | Hourly-summary max absolute error | Tolerance | Result |
|---|---:|---:|---:|---|
| DEV | 4.99866559e-07 | 4.98320432e-07 | 1.1e-06 | PASS |
| S | 4.99991089e-07 | 4.95755046e-07 | 1.1e-06 | PASS |
| M | 4.99999601e-07 | 4.89214102e-07 | 1.1e-06 | PASS |

All three tiers passed the independent numerical-reference comparison. This establishes agreement between the C++ program and a separately written Python/NumPy implementation of the same documented update assumptions. It is not validation against measured pollution data or instructor-supplied expected outputs.

### Recorded execution observations

| Tier | Earlier successful run | Freshly compiled run |
|---|---:|---:|
| DEV | 0.048663 s | Not re-recorded in latest check |
| S | 0.114832 s | 0.12007 s |
| M | 7.1576 s | 7.69513 s |

These are individual runs, not repeated benchmark averages. The A1.4 report separately retains the five-run DEV benchmark (average 0.023996 s). Timing observations from different runs should not be combined into a single benchmark average.

### Wind constraint status

| Tier | Maximum |u| | Maximum |v| | Component cap |
|---|---:|---:|---:|---|
| DEV | 3.398 m/s | 1.797 m/s | 3.0 m/s | Warning: old DEV input exceeds cap |
| S | 3.000 m/s | 1.800 m/s | 3.0 m/s | PASS |
| M | 3.000 m/s | 1.800 m/s | 3.0 m/s | PASS |

The project-cap stability check passes for the configured time steps. The DEV component-cap warning is retained transparently because its original input dataset was preserved.

## 9. Dataset storage note

The current S/M dataset files occupy approximately:
- S tier: 25.04 MB.
- M tier: 415.50 MB.
- Combined: 440.54 MB.

The M-tier `hourly_forcing.csv` alone is approximately 412.31 MB, above GitHub's normal 100 MB per-file limit. Do not attempt to push it as a normal Git object. Before publishing the repository, decide whether to use Git LFS or keep large generated datasets outside the repository and document the generation instructions. Ensure the chosen approach is agreed by all collaborators.

## 10. Known assumptions and limitations

1. Inputs are synthetic and Lahore-inspired, not measured Lahore observations.
2. DEV is a 64 x 64 development configuration, not the official S tier.
3. The decay coefficient of 0.01/hour is provisional.
4. Boundary handling uses a zero-gradient approximation by clamping out-of-grid neighbours to the nearest edge cell.
5. A distinct eastern crop-burning inflow is not implemented because a numerical boundary concentration or flux is not supplied in the available inputs.
6. Temperature and relative humidity are loaded but not used in the update equation because the supplied model does not define their influence.
7. District averages, population-weighted exposure, threshold advisories and hotspot reporting require additional geographical/population data and thresholds.
8. Numerical-reference agreement does not establish physical calibration.

## 11. Current Phase 1 status

- A1.1 problem analysis prepared.
- A1.2 decomposition design prepared.
- A1.3 serial implementation supports DEV, S and M; all three passed numerical-reference comparisons.
- A1.4 baseline characterization prepared with five-run DEV timing evidence and separately identified S/M execution observations.
- Parallel execution has not yet been implemented in this Phase 1 baseline.

The serial implementation is intended to serve as the correctness reference for later OpenMP, MPI and CUDA work.

## 12. Project integrity

The datasets are synthetic and must not be described as real Lahore monitoring measurements. Team members should review and understand the submitted source code, numerical assumptions and performance claims. AI assistance was used for explanation, debugging and documentation support; all claims should be checked against the actual project evidence and course instructions.
 
