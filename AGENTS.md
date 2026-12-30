# AGENTS.md — WATSON (dearwatson)

> Agent-facing guide for the `watson` (dearwatson) project.

## Read the `docs/` folder first

The `docs/` folder says how the project is meant to be worked on. Before anything beyond a trivial edit, read what applies, and
update it in the same change when you change what it describes:

| When you... | Read |
|---|---|
| write, change, run or fix tests; decide where a check belongs; touch the CI or `release.sh` | `docs/TESTING.md`: the types of test and their conditions, what runs at each stage of the life of a change (pull request, merge, night, release, after the release), the network policy, what a test may do |
| change what `Watson(...)`, `vetting(...)` or a report takes or writes | the README, this file, `docs/source/` and `docs/AGENTS_USER.md` (the guide that people copy as their `AGENTS.md`); `test_docs_smoke.py` fails when a document passes an argument that the call does not have |
| change a dependency or its pin | the dependency chain in the release section of `AGENTS.md` of the `ph/` folder; SHERLOCK's pin follows |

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
├── single_transit_vetting.py    # Sheets and card report of single-transit events (MORIARTY)
├── dv_stats.py                  # Data Validation statistics for WATSON-NET (Kepler, K2, TESS)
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

`watson/__init__.py` selects the `workqueue` threading layer of `numba` (unless `NUMBA_THREADING_LAYER` is set): `wotan` >= 2 runs
parallel kernels, and with the OpenMP layer a process forked after them is terminated when it runs one, which leaves
`multiprocessing.Pool.map` waiting for ever. `workqueue` does not admit parallel kernels called from several threads at once, so do
not call them from a thread pool. `watson/tests/test_fork_after_numba.py` covers it.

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
- `conda` (only for `release.sh`, which installs `tox-conda`; the tests and the CI use plain virtualenvs)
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
tox -e py311-gha        # what the pull request CI runs: offline, not slow, in parallel, then the timings alone
tox -e py311-local      # the tests of MAST and TRILEGAL (network) and the slow ones: the release runs it
tox -e py311-nightly    # the network tests with retries and the slow ones: the night runs it
```

- The test types and conditions (`unit`, `integration`, `e2e`, `smoke`, `regression`, `perf`; `network`, `slow`) are markers declared in
  `pytest.ini`; a test with no type is a `unit`. `docs/TESTING.md` says what each one means and what runs when.
- `tox.ini` no longer requires `tox-conda`: the CI runner has no conda, and with it no test ran (the job was green after 20 s).
  `release.sh` installs `tox-conda` itself, so the release builds its environments with conda; elsewhere tox builds virtualenvs.
- `WATSON_TEST_WORKERS` sets the workers (2 by default); `WATSON_TEST_NETWORK_DELAY` the seconds between network tests (2).
- Check the number of tests that a CI run executed, not its colour.

### Run Tests (pytest directly)

```bash
pytest -m "not network and not slow and not perf" watson/tests    # the fast offline tier
pytest -m "perf and not network" watson/tests                       # the timings, alone
pytest -m network watson/tests                                      # MAST, TRILEGAL, the WATSON-NET weights
pytest -x watson/tests/test_fov_pixels.py                           # the loop of one developer: -x is for this
```

The gate does not use `-x` (it reports everything that fails) and no longer uses `--forked` (it is not needed and it forced
`pytest<9`, which `pytest-forked` still requires).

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
    cadence=[120],
    author=['SPOC'],
    cpus=os.cpu_count() // 2,
    clean=True
)
```

**Result:** `output_dir` will contain PNG plots, CSV metrics, TRICERATOPS results, and PDF reports (`*_transits_validation_report.pdf`, `_summary.pdf`).

### Release testing requirement

Watson releases must run both the offline tests (`py311-gha`) and the tests that need the services (`py311-local`: the
`network` and `slow` ones). Those exercise MAST/TRILEGAL/TPF downloads, the WATSON-NET weights, TRICERATOPS, FOV generation and
PDF report creation, so the release host must have network access and the Poppler `pdfinfo`/`pdftoppm` tools installed. A
service that cannot be reached skips its tests with the reason in the report: read the skips, a skip is not a pass. After the tests,
`release.sh` builds the package and checks it in a clean environment (`tools/verify_package.sh`); after the release,
`tools/verify_release.sh VERSION` checks the published one.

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
tox -e py311-gha                              # the pull request gate; docs/TESTING.md has the other stages
# or directly, the loop of one developer:
pytest -x watson/tests/
```

## Pools and threads

Every `Pool` of the package starts its workers with `_one_blas_thread_per_worker`: a pool is the parallelism, and with the BLAS
threads free every worker starts one per core and they wait for one another (the decomposition of the field-of-view figure,
1200 x 169, took 1.7 s on a busy machine and 8 ms with one thread). `test_scenario_workers.py` walks the code and fails for a
`Pool` without an initializer. Do not assert seconds in a test: compare with the alternative measured in the same process, or
check a property that does not depend on the clock (see `test_fov_pixels.py`).

## The statistics of the Data Validation

WATSON-NET was trained with three scalars of the Kepler DR25 Data Validation: the bootstrap FAP and the temperature and albedo
statistics. `watson/dv_stats.py`, a port of the public source of the Kepler pipeline, measures them for every mission; the simpler
methods of `Watson.__process` are only the fallback when it fails (the log has the error). What to know before touching it:

- **`albedo_stat` has the sign of DR25**, `(A - 1) / error`: above 3 fails. `HabitabilityCalculator` of `lcbuilder` returns the opposite
  sign and `Watson.__process` changes it. Do not feed the network with the other one.
- The cadence and the segments (sectors, orbits) come from the times: **do not add a calendar of sectors**. Only Kepler, a finished
  mission, has the limits of its quarters written, because cutting at its monthly pauses made the values worse. What differs between
  missions is in `KEPLER`, `K2` and `TESS`.
- It wants the PDCSAP flux, not a detrended curve: with the numbered curves of SHERLOCK it reads `lc_0.csv`.
- The gaps are filled with a random draw, so the values move with the seed: the metrics are the mean of five seeds, and `dv_stats.csv`
  has every one. Look at it when a score is close to a threshold.
- The comparisons with DR25 and with the SPOC reports are in the docstring of the module. In TESS the scale is right and the order of
  the signals is only roughly reproduced: a TESS score of WATSON-NET is not equivalent to a Kepler one. K2 was not compared.

## The field-of-view figure

`Watson.plot_tpf` draws the light curve of every pixel of the TPF in **one matplotlib axes** (169 axes of their own cost seconds).
Every pixel loses the background that the pixels share (the two main common modes of an SVD of the cube, each with its own
amplitude: the scattered light is additive and its amplitude changes across the field) and its own slow trend, and is shown in
units of its own noise. The first and last day of every orbit and the instants when most of the field moves at once are grey and
not counted. The numbers (1 d trend, 2 modes, 1 d of border, 4 sigma and 30 % for the glitches) were chosen on two cutouts of one
star and not validated elsewhere: say so if you change or rely on them. A map of the strongest dip of every pixel was tried and
removed: on 5 other targets it did not rank an injected eclipse first where the field already had larger dips.

## The single-transit sheets

`watson/single_transit_vetting.py` draws one sheet per single-transit event and a report that starts with a table of cards.
The colour policy is a decision of the user (2026-12-07), not a style: **red only when a mandatory filter of MORIARTY fails**
(`MANDATORY`: `Rules`, `S/N red`, `Shape ΔBIC`, `Gap distance`, `Background`, the last only for the calibrated veto);
every other check goes through `apply_policy`, which turns its red into amber with a `strong` note. The `Network` card is amber
below the calibrated threshold (0.90; 0.55 at 1200 s or more, `LIMITS`). A new check is optional unless MORIARTY rejects events
with it; if you add a mandatory one, add its title to `MANDATORY`, the README and the CHANGELOG. A sheet never raises: wrap new
parts in `_try`. Hosts (SHERLOCK) draw their own header, logo and target information: keep `prepare_report`,
`cards_table`, `report_figures(header=False)` and `figure_image` free of any page identity. The pixel analysis reads a
cutout dict (`time`, `flux` with the background added back, `quality`, `wcs`, `sector`, `source`, `cadence_s`) from a local
pixel file (`read_pixel_file`, `pixels=`) or from TESScut (`query_cutout`): keep both producing the same keys, and keep the
card title `Pixel photometry` independent of the source (the cards table columns are named after it).

## Documentation goes in the same pull request

**Every pull request updates the documentation that its change touches, everywhere it is written, in that same pull request**:
`README.md`, `docs/`, this file, `CHANGELOG.md` (under *Unreleased*), docstrings and the examples. Performance changes included: a
number, a default, a log line, a file or a limitation that changed. Search them for the old behaviour before you open the pull
request (`grep -rn`), and put a `Docs` section in the description with what you updated or why nothing needed to be. When the
change is consumed by SHERLOCK, the pull request that bumps its pin there updates its documents. Numbers in documents say where
they come from (target, machine, repetitions) and are ratios, not promises in seconds.
