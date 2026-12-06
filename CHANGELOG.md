# Changelog

## Unreleased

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
