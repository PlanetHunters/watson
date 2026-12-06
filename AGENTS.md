# AGENTS.md — WATSON (dearwatson)

> Agent-facing guide for the `watson` (dearwatson) project.

## Before Making Changes

Always understand the user's question or command fully before writing any code. If there is any ambiguity or doubt about what to change, ask clarifying questions. Only make edits when the action is clear and unambiguous. Do not assume intent — confirm it.

## Project Intent

**WATSON** (Visual Vetting and Analysis of Transits from Space ObservatioNs) is a Python package for visually vetting transiting exoplanet candidates detected by space-based photometry missions (TESS, Kepler, K2). It automates many checks found in NASA SPOC Data Validation reports, including transit shape analysis, odd-even checks, weak secondary detection, centroid shifts, optical ghost diagnostics, FPP computation via TRICERATOPS, and optional AI analysis (WATSON-NET, GPT-4o).

- **Package:** `dearwatson`
- **Author:** M. Dévora-Pajares
- **Repository:** https://github.com/PlanetHunters/watson
- **Documentation:** https://dearwatson.readthedocs.io

## Architecture

```
watson/
├── watson.py                    # Core class (~2700 lines)
├── report.py                    # PDF report generation
├── neighbours.py                # Neighbour star catalog queries
├── data_validation_report/
│   └── DvrPreparer.py          # Download official DV reports
├── tpfplotterSub/               # TPF/FOV plotting subpackage
│   ├── tpfplotter.py
│   └── tpfplotter_py2.py
├── tests/
│   └── test_watson.py
└── resources/
```

### Key Classes

| Class | Role |
|-------|------|
| `Watson` | Main orchestrator. `vetting(...)` runs the full pipeline. |
| `TriceratopsThreadValidator` | Wraps TRICERATOPS for false-positive validation. |
| `Report` | Generates PDF vetting reports via ReportLab. |
| `DvrPreparer` | Downloads official mission Data Validation Reports. |

### Execution Flow

1. Instantiate `Watson(object_dir, output_dir)`.
2. Call `vetting(id, period, t0, duration, depth, ...)`.
3. Optionally downloads light curves / TPFs via `lcbuilder`.
4. Runs TRICERATOPS validation to compute FPP/NFPP. It runs in a **forked process at the same time** as steps 5-8 and the DVR
   (they do not need each other until the report; it writes only to its own `triceratops/` directory), and is joined before the
   Bayesian update. The TRILEGAL population is downloaded **once**, before the copies of the target are made (a copy made earlier
   asked the web service again, one wait per scenario), and the scenarios are validated **at the same time** (one per two cpus,
   four at most, as many as the free memory holds, ~2 GB each) with a new random seed in every process: a forked process inherits
   the state of the generator, and without a new seed every scenario is the same one.
5. Generates folded-curve, odd/even, secondary-event plots.
6. Computes per-cadence SNRs, bootstrap FAP.
7. If TPFs exist: runs centroid shifts, optical ghost, source offset, per-pixel BLS in parallel.
8. Optionally runs WATSON-NET and/or GPT-4o analysis.
9. Writes `metrics.csv` and generates PDF report(s).

## Entrypoints

No registered `console_scripts`. Primary usage is as a Python library.

### Library Entrypoint

```python
from watson.watson import Watson
import os

watson = Watson(object_dir='./data', output_dir='./results')
watson.vetting(
    id="TIC 307210830",
    period=1.049,
    t0=1354.716,
    duration=54,       # minutes
    depth=0.158,       # ppt
    depth_err=0.01,
    sectors='all',
    rp_rstar=0.01205,
    a_rstar=9,
    ra=124.531756,
    dec=-68.312999,
    cadence=[120],
    cpus=os.cpu_count() // 2,
    clean=True
)
```
## Environment Setup

### Prerequisites

- Python `>= 3.11`
- `conda` (tox-conda is used for tests)
- OS build tools: `build-essential`, `libssl-dev`, `gfortran`, `gcc`

### Conda Environment Setup

```bash
cd /path/to/watson
conda create -n watson311 python=3.11
conda activate watson311

# Install build deps first (critical pin)
pip install numpy==2.1.1 Cython==3.0.6 wheel 'setuptools<71'

# Then install the package
pip install -e .
```

**Important:** `setuptools` must be `<71` because `pytransit==2.6.14` requires `pkg_resources` at load time.

## Build & Test

### Run Tests (tox — recommended)

```bash
tox
```

- Uses `tox-conda` to provision a Python 3.11 environment.
- Installs `pytest`, `pytest-forked`, `pytest-xdist`, `numpy==2.1.1`, `Cython`, `setuptools<71`.
- Command: `pytest --forked -n 1 -v -x watson/tests/`

### Run Tests (pytest directly)

```bash
pytest --forked -n 1 -v -x watson/tests/
```

## Execution Recipes

### Use Case A: Import and run as a library

```python
import os
from watson.watson import Watson

object_dir = os.getcwd() + '/my_data'
output_dir = os.getcwd() + '/my_results'
os.makedirs(output_dir, exist_ok=True)

watson = Watson(object_dir=object_dir, output_dir=output_dir)
watson.vetting(
    id="TIC 307210830",
    period=1.0491800670761966,
    t0=1354.7155898963902,
    duration=54,
    depth=0.158,
    depth_err=0.01,
    sectors='all',
    rp_rstar=0.01205,
    a_rstar=9,
    ra=124.531756290083,
    dec=-68.3129998725044,
    cadence=120,
    cpus=os.cpu_count() // 2,
    clean=True
)
```

**Result:** `output_dir` will contain PNG plots, CSV metrics, TRICERATOPS results, and PDF reports (`*_transits_validation_report.pdf`, `_summary.pdf`).

### Release testing requirement

Watson releases must run both the deterministic unit tests and the marked
integration tests. The integration tests exercise MAST/TRILEGAL/TPF downloads,
TRICERATOPS, FOV generation, and PDF report creation, so the release host must
have network access and the Poppler `pdfinfo`/`pdftoppm` tools installed.

Use the mandatory command:

```bash
bash release.sh VERSION --tests --integration
```

The release script must abort if either test group fails.

### Use Case B: Run the example notebook

```bash
cd /path/to/watson/examples/TOI-175
jupyter notebook TOI-175-vetting.ipynb
```

### Use Case C: Run tests

```bash
cd /path/to/watson
tox
# or directly:
pytest --forked -n 1 -v -x watson/tests/
```

## Pools and threads

Every `Pool` of the package starts its workers with `_one_blas_thread_per_worker`: a pool is the parallelism, and with the BLAS
threads free every worker starts one per core and they wait for one another (the decomposition of the field-of-view figure,
1200 x 169, took 1.7 s on a busy machine and 8 ms with one thread). `test_scenario_workers.py` walks the code and fails for a
`Pool` without an initializer. Do not assert seconds in a test: compare with the alternative measured in the same process, or
check a property that does not depend on the clock (see `test_fov_pixels.py`).

## The field-of-view figure

`Watson.plot_tpf` draws the light curve of every pixel of the TPF in **one matplotlib axes** (169 axes of their own cost seconds).
Every pixel loses the background that the pixels share (the two main common modes of an SVD of the cube, each with its own
amplitude: the scattered light is additive and its amplitude changes across the field) and its own slow trend, and is shown in
units of its own noise. The first and last day of every orbit and the instants when most of the field moves at once are grey and
not counted. The numbers (1 d trend, 2 modes, 1 d of border, 4 sigma and 30 % for the glitches) were chosen on two cutouts of one
star and not validated elsewhere: say so if you change or rely on them. A map of the strongest dip of every pixel was tried and
removed: on 5 other targets it did not rank an injected eclipse first where the field already had larger dips.

## Documentation goes in the same pull request

**Every pull request updates the documentation that its change touches, everywhere it is written, in that same pull request**:
`README.md`, `docs/`, this file, `CHANGELOG.md` (under *Unreleased*), docstrings and the examples. Performance changes included: a
number, a default, a log line, a file or a limitation that changed. Search them for the old behaviour before you open the pull
request (`grep -rn`), and put a `Docs` section in the description with what you updated or why nothing needed to be. When the
change is consumed by SHERLOCK, the pull request that bumps its pin there updates its documents. Numbers in documents say where
they come from (target, machine, repetitions) and are ratios, not promises in seconds.
