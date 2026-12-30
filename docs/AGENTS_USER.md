# WATSON for the people who use it: a guide for AI agents

Copy this file as the `AGENTS.md` of the project where you use `dearwatson` (WATSON), so that your assistant knows how to run
it. It says what to run, what to ask before, and what not to do. The developers' guide is `AGENTS.md` in the repository.

WATSON vets a transit candidate: it checks it with the light curve, the target pixel files and the field around the star, validates
it statistically with TRICERATOPS, optionally scores it with the deep-learning model WATSON-NET (IATSON) and writes a report. Most
people reach it through SHERLOCK (`python -m sherlockpipe.vet --candidate N`); this page is for calling it directly from Python.

## Rules for the agent

1. **`output_dir` is deleted if it exists.** `Watson(object_dir, output_dir).vetting(...)` removes `output_dir` before it starts.
   Give it a new directory every time, never the directory of your inputs and never one with something you want to keep.
2. **Ask before you run it.** A vetting downloads data, waits for TRILEGAL and simulates scenarios: **1 to 8 minutes** in the tests of the
   repository (`cpus=1`, 58 to 445 s on a shared machine), and more on a long light curve or with the stored files missing. Say what you are going to run and with how
   many cpus, and wait for the answer.
3. **It needs the network** (MAST for the light curve, the TPFs and the DVR; the TRILEGAL web service for the stellar population).
   The first time it also downloads the weights of WATSON-NET (about 13 files, from Dropbox) into `~/.watson`.
4. **Memory.** The TRICERATOPS scenarios run at the same time, one per two cpus (four at most), and each holds about 2 GB; the number
   of them follows the free memory. Do not raise `cpus` on a small machine without saying so.
5. **Do not edit the results.** Read them. If something is wrong, say what and let the person decide.
6. **WATSON turns off the verification of TLS certificates** for every request of the process (`watson/__init__.py` replaces
   `requests.Session.request`). Do not use it in a process that talks to anything that needs a secure channel, and tell the person.

## Install

```bash
pip install numpy==2.1.1 Cython wheel 'setuptools<71'   # first: pytransit needs pkg_resources at import
pip install dearwatson
```

System tools: a C compiler (`gcc`) and `poppler-utils` (`pdftoppm`, `pdfinfo`) for the PDF reports. The installation is checked by
`tools/verify_package.sh` in the repository.

## The call

```python
import os
from watson.watson import Watson

object_dir = "my_target"          # the inputs, see below
output_dir = "my_target/vetting"  # NEW: it is deleted if it exists
Watson(object_dir, output_dir).vetting(
    "TIC 25155310", 3.2899, 1327.51, 199, 6.082, 0.25, [1, 2], 0.07571,   # id, period (d), t0 (d), duration (MINUTES),
                                                                             # depth (PPT), depth_err (ppt), sectors, rp_rstar
    a_rstar=20, cadence=[120], author=["SPOC"],
    lc_file=object_dir + "/lc.csv", lc_data_file=object_dir + "/lc_data.csv",
    tpfs_dir=object_dir + "/tpfs", apertures_file=object_dir + "/apertures.yaml",
    star_file=object_dir + "/params_star.csv",
    cpus=1, clean=False)
```

It is the call of the test `test_vetting_by_files`, with the paths of a SHERLOCK results directory. The units are the ones of the docstring: the duration is in **minutes**, the
depth in **ppt** (parts per thousand), the period and the epoch in days. `sectors` is the list of sectors, quarters or campaigns.

The inputs in `object_dir` are those that SHERLOCK writes in the results directory of a target: `lc.csv`, `lc_data.csv`,
`params_star.csv`, `apertures.yaml` and `tpfs/`. Without `lc_file` and the other paths WATSON downloads the light curve itself
(`Watson(...).vetting("TIC ...", period, t0, duration, depth, depth_err, [sectors], rp_rstar, cadence=[120], author=["SPOC"], cpus=1)`,
the test `test_vetting_by_params`).

Useful options: `transits_list` (a list of `{'t0':..., 'depth':..., 'depth_err':...}` for the transit-by-transit analysis),
`create_fov_plots=True` with `ra`, `dec` and `cadence_fov` (field-of-view plots), `iatson_enabled=True` (WATSON-NET),
`triceratops_scenarios` (5 by default), `clean=False` (keep the intermediate files), `legacy_report=True` (the old portrait report).
`only_summary` is ignored by the report of today.

## What it writes in `output_dir`

- `<id>_transits_validation_report.pdf`: **the report**, landscape and compact (verdict and signal, WATSON-NET and TRICERATOPS, source
  offset and centroids, every single transit as a thumbnail, detailed sheets only for the flagged transits). The separate
  `*_summary.pdf` and one PNG per transit no longer exist (they do with `legacy_report=True`).
- `metrics.csv`: the checks and whether they passed. The bootstrap FAP and the temperature and albedo statistics are
  measured as in the Data Validation of the Kepler pipeline (give the PDCSAP flux in `lc_file`), what WATSON-NET was trained with;
  `dv_stats.csv` has the values of every random filling of the gaps. `triceratops/`: the TRICERATOPS output, `triceratops/validation.csv` has the FPP
  and NFPP of every scenario and their mean. `folded_cadences.png`, `odd_even_folded_curves.png`, `transit_depths.png`: plots that the
  report is made of. With `create_fov_plots=True`: `fov_sector_*` (the field around the star) and `fov_Flux_pixels[S].png` (the light
  curve of every pixel).

How to read the result: the verdict page of the report says which checks failed and why. WATSON reports the FPP and NFPP of
TRICERATOPS, it does not decide the threshold for you: a low FPP and an NFPP close to zero are what a validation looks for. The figure
of the pixels is a screening aid: red points are below -3 sigma of their pixel and it does not say which star dips. A vetting is a reason
to look closer, not a discovery.

## When it fails

- `SocketBlockedError`, timeouts, `RemoteServiceError`: MAST or TRILEGAL did not answer. Try again later; do not loop.
- The field of view is empty and no error is raised: `vetting_field_of_view` catches its own errors and logs them; read the log.
- A TRICERATOPS stage that dies of memory: use fewer `cpus`.
- `Terminating: fork() called from a process already using GNU OpenMP` and the run never ends: parallel `numba` code (`wotan`) ran
  before `watson` was imported. Import `watson` first, or set `NUMBA_THREADING_LAYER=workqueue` before starting Python.

## Single-transit events

For single-transit events (for example those of MORIARTY) use `watson.single_transit_vetting.single_transit_report(events,
frames, path)`: a table of cards for all the events and one sheet per event. Red card: a mandatory filter of MORIARTY fails (rules
and fit, S/N corrected for red noise, shape, distance to a long gap, background veto); amber: an optional check warns, or the network
score is below its calibrated threshold. Amber with a `strong` note (the dip located on a neighbour, a known asteroid on the star)
deserves a look before any follow-up. The sheets query MAST, TESScut, SkyBoT and ExoFOP when `online=True`; offline they still draw
what the light curve allows. Pass `pixels=` (local target pixel files or a directory such as SHERLOCK's `tpfs/`) to draw the pixel
panels from them, offline too; TESScut is then queried only for events that no local file covers.
