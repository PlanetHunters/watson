# Changelog

## Unreleased

### 3.0.1

- `exoml==1.7.1` and `lcbuilder==1.0.1`: a fix for the errors of masked light curves and a stricter detection of strong
  periodicities in the automatic detrend. No change in watson code.

### Breaking

- `exoml` 1.7.0 and `lcbuilder` 1.0.0: the transit search package is upstream `transitleastsquares` 2.5.2 instead of the
  `foldedleastsquares` fork, and `wotan` is 2.1.6.

### Added

- `watson/dv_stats.py`: `bootstrap_fap`, `temp_stat` and `albedo_stat` are now measured with the algorithms of the Data Validation of the
  Kepler pipeline, whose DR25 values trained WATSON-NET, on Kepler, K2 and TESS light curves of any cadence. The cadence and the segments
  come from the times: new TESS sectors need no change. The metrics are the mean of five random fillings of the gaps, and every one is
  written to `dv_stats.csv`. **The WATSON-NET scores change.** The simpler methods stay as a fallback when the computation fails.

- `watson/dv_stats.py` and `watson/resources/kepler_master_pulse.txt` derive from the Kepler pipeline of NASA and are under the NASA Open
  Source Agreement 1.3 (text in `watson/resources`), with the notice and the alterations in their headers.

### Fixed

- The vetting no longer hangs in the pixel plots with `wotan` 2: `watson` selects the `workqueue` threading layer of `numba`, so the
  forked workers survive (unless `NUMBA_THREADING_LAYER` is set, or parallel `numba` code ran before importing `watson`).
- The pixel plots of the vetting no longer crash with `astropy` 8, which rejects `pandas` columns in `WCS.pixel_to_world`.
- `albedo_stat` has the sign of DR25 for every mission, `(albedo - 1) / error`, as in the training of WATSON-NET, and fails above 3: only an
  albedo significantly above 1. The old check (`(1 - albedo) / error` of at least 3) only worked with the albedo in wrong units; with the
  right ones it failed 96 % of the confirmed planets of a sample of 350 KOIs, and the new one none.
- `Watson.compute_bootstrap_fap` resampled `time` and `flux` together and evaluated BLS on a single period `[period]`, so `power / median(power)` was always `1.0` and `bootstrap_fap` was always `0` even for pure white noise. It now resamples only the flux against the original timestamps and evaluates the full period grid (with the candidate period included).
- `Watson.initialize_lc_and_tpfs` now passes `flux_err` to `LcbuilderHelper.mask_transits` when masking prior candidates (`transits_mask`), so flux uncertainties are preserved instead of becoming `NaN` and the secondary-eclipse SNR test stays valid for candidate >= 2.
- The geometric albedo check in `Watson.__process` converted `rp` to Earth radii before calling `HabitabilityCalculator.calculate_albedo` (which expects solar radii, shrinking the albedo by ~12,000x), and used the per-point standard deviation instead of the uncertainty of the median for `sec_depth_err`. Both are now fixed.
- `Watson.plot_folded_curve` raised `ValueError` in `pearsonr` whenever the odd and even binned curves had different lengths (common on 30-minute cadences), aborting vetting without metrics. The even curve is now interpolated onto the odd bin phases before computing the correlation.
- Source-offset sky distances (`transit_offset_pos`) and RA offset error circles in `Watson.plot_folded_tpfs` now multiply RA differences by `cos(dec)` so offsets at high declination are not overestimated.
- `Watson.execute_triceratops` allocated 5-row result arrays regardless of `triceratops_scenarios`, raising `IndexError` when `scenarios > 5` and diluting the averaged limb-darkening and flux-ratio arrays with zeros when `scenarios < 5`. The arrays are now sized from `len(validation_results)`.
- `Watson.vetting` and `Watson.vetting_with_data` now default `triceratops_sigma_mode` to `'values_snr'` (matching `sherlockpipe.vet`), instead of `'flux_err'` which passed the single-point uncertainty rather than the binned uncertainty to TRICERATOPS. Updated the `execute_triceratops` docstring accordingly.

### Dependencies

- `exoml==1.6.4`: the MORIARTY search measures the background within two durations of the event, so the `Background` card and its veto no
  longer react to scattered light hours away from a transit.
- `exoml==1.6.3` (with `lcbuilder==0.28.2` and `foldedleastsquares==1.1.15`): same search results, much faster work after
  the period search.
- `exoml==1.6.2` (with `lcbuilder==0.28.1`): `LcbuilderHelper.correct_epoch`, which the Kepler and K2 vetting uses for the epoch,
  moves Kepler and K2 epochs given in BJD to BKJD (it used BTJD, 2167 d off). Epochs already in mission time, as those of SHERLOCK
  candidates, are unchanged.

### Dependencies

- `exoml==1.6.1` (a known transit is named before a missing S/N in the MORIARTY selection; SHERLOCK pins the same).

### Single-transit sheets: local pixel files

- The pixel panels and cards (mean image, out-minus-in image, own photometry, dip location) take a local target pixel file
  when one covers the event (`pixels=` in `prepare_sheet`, `single_transit_sheet`, `prepare_report` and
  `single_transit_report`; for example SHERLOCK's `tpfs/`), and query TESScut only for the events no local file covers.
  A SPOC TPF has the cadence of the light curve (120 s) instead of the 200-1800 s of the full-frame images, and needs no
  download. New helpers: `pixel_files` (index from the headers), `pixel_file_at`, `read_pixel_file`.
- The card `FFI photometry` is now `Pixel photometry` (cards table columns `pixel_photometry_*`); its note and the panel
  titles say where the pixels come from (`TPF 120 s`, `FFI 600 s`).

### Dependencies

- `exoml==1.6.0` (the calibrated MORIARTY search `search_star` and its model download; this package does not call it, SHERLOCK does).

### Added

- `watson.single_transit_vetting`: a one-page vetting sheet per single-transit event and a report with a table of cards
  for all the events. Checks: S/N, transit shape against a step, a sinusoid and a polynomial, distance to gaps, the
  background (asteroids, scattered light), centroids, pointing, known asteroids (SkyBoT), neighbours, own photometry of the
  full-frame images, the location of the dip in a difference image (with image-motion and "dimming elsewhere" flags), the
  TOI and CTOI catalogues and the periods allowed by the other epochs.
- Cards **Network** (score against the calibrated threshold of MORIARTY, 0.90 and 0.55 at 1200 s or more: amber below)
  and **Rules** (a priori rules and fit: red when one rejects the event); `SingleTransitEvent` has `selection` and `status`.
- Pieces for a host report with its own identity (SHERLOCK): `prepare_report` (events, inputs and cards, most worrying
  first), `cards_table` (one row per event with `verdict` and the colour, value and note of every card; `CARD_COLOURS`),
  `report_figures(..., header=False)` (pages without the title line) and `figure_image` (PNG cropped to the content).
  `single_transit_report` is built from them and takes `cards_csv`.

### Changed

- Card colours: red only when a mandatory filter of MORIARTY fails (rules, S/N, shape, gaps, background veto); an
  optional check is at most amber, with a `strong` note when it would have been red. The background card is red only for
  the calibrated veto; the background-added-back test alone is amber. The cards shrink to fit 14 in a row and the
  summary table uses short column labels on two lines.

### Testing and CI

- **The pull request CI ran no test.** `tox.ini` required `tox-conda`; the runner has no conda, tox said `ERROR: Cannot locate the
  conda executable` and the job was green after 20 seconds. `tox.ini` no longer requires it (`release.sh` installs it itself) and the
  CI runs `py311-gha`: the offline tests, not slow, in parallel by file and without `-x`, then the timings alone; plus a `package` job
  that builds the wheel, installs it in a clean environment and checks it (`tools/verify_package.sh`).
- Test types and conditions are markers (`pytest.ini`): `unit` (the default), `integration`, `e2e`, `smoke`, `regression`, `perf`,
  `network`, `slow`. The old `integration` marker (needs the network) is `network` now. `docs/TESTING.md` is the strategy: what
  runs in a pull request, at night (`.github/workflows/nightly.yml`), in the release and after it.
- A `network` test is skipped, not failed, when MAST or TRILEGAL cannot be reached or answers a service error
  (`watson/tests/service_errors.py`, `conftest.py`). `WATSON_TEST_NETWORK_DELAY` sets the seconds between network tests.
- `release.sh --tests` runs `py311-gha` and `tools/verify_package.sh`; `--integration` runs `py311-local` (network and slow tests).
  `tools/verify_release.sh VERSION` checks the published package in a clean container.
- `test_docs_smoke.py` fails when a document passes an argument that `Watson(...)` or `vetting(...)` does not have.
- One log file per xdist worker (`pytest_output-gwN.log`): they all truncated the same file.
- Three of the four vetting tests (`test_vetting_by_params`, `..._with_fov`, `..._with_transits_list`) failed with the network up:
  they expected the `*_summary.pdf`, exactly 33 files and one PNG per single transit, which the landscape report of 2.1.0 does
  not write. They check the report PDF and the files that it reads now. All six tests that need MAST, TRILEGAL or the WATSON-NET
  weights are `network` and `slow` (58 to 445 s each).
- `docs/AGENTS_USER.md`: a guide for the people who use WATSON, to copy as their `AGENTS.md`. Rule 1: `Watson.vetting` deletes its
  `output_dir` if it exists.

### Performance

- The TRICERATOPS validation runs in a forked process at the same time as the DVR, the plots and the networks of the rest of the
  vetting, and is joined before the Bayesian update (2.3.0). Without `fork` it runs in line.
- The TRILEGAL population is downloaded once, before the target is copied for every scenario (2.2.0). The scenarios are validated
  at the same time, one per two cpus, four at most and as many as the free memory holds (~2 GB each), each with its own random
  seed (2.3.0). TIC 305048087 sector 2, 8 hardware threads (4 physical cores), 5 scenarios: 273 s to 191 s, same files.
- The light curve of every pixel in the field-of-view figure is drawn in one axes: 3 to 6 times faster than the previous figure, 16
  to 22 times faster than the lightkurve one (2.4.0).
- Every pool starts its workers with one BLAS thread (2.4.0).

### Changed

- `fov_Flux_pixels[S].png` is the flux of every pixel without the background that the pixels share (two common modes of an SVD, each
  with its own amplitude) and without its own slow trend, every panel in units of the noise of its pixel. The first and last day of
  every orbit and the instants when most of the field moves at once are grey and not counted; the points below -3 sigma are red;
  next to the pixels there are a map of the light of every pixel and a legend. Before, it was the raw flux, dominated in every pixel
  by the scattered light of the sector (2.2.0 divided it by its trend, which left the borders of the orbits out of scale; 2.4.0).

- The vetting report is now a compact landscape PDF: verdict and signal,
  WATSON-NET and TRICERATOPS, source offset / centroids / optical ghost with
  the per-sector pixel maps, every single transit as a thumbnail, and detailed
  sheets only for the flagged transits (deepest, shallowest, closest to the
  candidate depth and every depth outlier above 2.5 sigma, at most 12).
  A TIC with 62 transits goes from 83 pages / 66 MB to 7 pages / under 1 MB.
- The separate `*_summary.pdf` is no longer generated and `only_summary` is
  ignored by the landscape report. The per-transit PNGs are only produced with
  `legacy_report=True`.
- If the landscape report cannot be built, `Watson.vetting` falls back to the
  legacy portrait report. A page that fails becomes a stub that says why.

### Added

- `legacy_report` argument of `Watson.vetting` and `Watson.vetting_with_data`
  to keep the old portrait report.

## 2.0.0 - 2026-10-17

### Breaking changes

- WATSON-NET scores now weight TRICERATOPS planet and false-positive scenarios
  directly; the previous training-set prior correction is removed.
- `Watson.compute_bayesian_fpp` no longer accepts
  `training_planet_fraction`, and `bayesian_fpp.csv` no longer includes that
  column.

### Added

- Forward optional external ground-based light curves and filter names to
  TRICERATOPS+.
- Add an integration-test group covering network-backed vetting and report
  generation.

### Fixed and updated

- Pin `MeepMeep==0.8.0` to remain compatible with `PyTransit==2.6.14`.
- Update the ExoML dependency to 1.4.0.
- Use the selected TRICERATOPS sigma mode directly and remove the legacy
  Eleanor fallback from neighbor-lightcurve processing.
- Improve MAST TLS handling, report generation, and API documentation.
