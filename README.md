# Horn Optimizer

Bayesian optimization workflow for FLUKA horn geometries.

This repository contains the Python optimizer, the FLUKA input template, the
magnetic-field parameter file, and the FLUKA user-routine build directory needed
to evaluate candidate horn designs.

## What it optimizes

`optimizer/optimize_horn.py` searches over a horn design space that includes:

- longitudinal and total momentum parameters for the horn trajectory model
- horn current
- neck radius and neck eccentricity
- downstream horn eccentricity and geometry mode
- AP0 acceptance and Twiss-quality terms

For each trial, the script generates a FLUKA input deck from
`optimizer/template.inp`, writes runtime field data, runs FLUKA, parses the
scoring files, and reports an Optuna objective value.

## Repository layout

```text
.
├── build/
│   ├── Makefile
│   ├── magfld.f
│   ├── mgdraw.f
│   └── flukamy
└── optimizer/
    ├── FieldPars.dat
    ├── optimize_horn.py
    └── template.inp
```

`build/` is expected to live at the repository root. The optimizer defaults to
`../build/flukamy` relative to `optimizer/optimize_horn.py`.

## Requirements

- Python 3.10+
- FLUKA installed locally
- NumPy
- Pandas
- SciPy
- Optuna

Install the Python dependencies into your preferred environment:

```bash
python -m pip install numpy pandas scipy optuna
```

The default FLUKA paths in the current workflow are:

```text
FLUPRO=/home/prateek/muon/fluka
build Makefile FLUKA=/home/prateek/muon/fluka
build Makefile FLUKABIN=/opt/FLUKA_CERN/fluka4-4.0/bin
```

Adjust these paths in your environment or in `build/Makefile` if your FLUKA
installation lives somewhere else.

## Quick start

Run a short optimization from the repository root:

```bash
python optimizer/optimize_horn.py --trials 20 --seed 1
```

Skip rebuilding the FLUKA executable when `build/flukamy` is already current:

```bash
python optimizer/optimize_horn.py --trials 20 --seed 1 --no-build
```

Use a named study and SQLite storage for resumable runs:

```bash
python optimizer/optimize_horn.py \
  --trials 100 \
  --study-name horn_ap0_scan \
  --storage sqlite:///horn_ap0_scan.db \
  --seed 42
```

Trial inputs and score files are written under `optimizer/trials/` by default.
CSV logging is written beside the optimizer unless overridden with command-line
options.

## Build notes

The executable in `build/flukamy` is produced from the FLUKA user routines:

```bash
cd build
make clean
make
```

`magfld.f` reads `ellipse_lut.dat` at runtime for elliptical field profiles.
The optimizer validates this reader before launching FLUKA so geometry and field
generation stay synchronized.

## Output

Each successful trial records:

- accepted AP0 particles inside the target 4D phase-space boundary
- useful flux in the requested momentum window
- Twiss beta quality penalties
- horn geometry metadata, including mode, body count, end position, and outer
  radius

The Optuna objective is designed to reward accepted flux while discouraging poor
beam quality and invalid FLUKA runs.

## Typical workflow

1. Confirm FLUKA paths in `build/Makefile`.
2. Run a small seeded scan with `--trials 5` to validate the installation.
3. Launch a larger study with SQLite storage so it can be resumed.
4. Inspect the generated CSV log and best trial parameters.
5. Re-run selected designs from their generated trial input decks as needed.

## License

No license has been specified yet. Treat this repository as private research
software unless a license is added.
# horn_optimization
# horn_optimization
