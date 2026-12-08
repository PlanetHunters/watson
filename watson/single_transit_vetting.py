"""Single-transit vetting: a one-page vetting sheet for a single-transit candidate.

The sheet puts on one landscape page what is needed to judge a single transit by eye, with a row of coloured
warnings on top (green: nothing to report; red: a mandatory filter of MORIARTY fails; amber: an optional check warns
or the network score is below its calibrated threshold; grey: not measured; blue: information):

- the segment with the event, and the network score around it (when given);
- the event with the fitted box and three non-transit explanations of a dip (a step, a sinusoid, a polynomial);
- the flux with the SPOC background added back (an over-estimated background, usually an asteroid crossing the
  background pixels, makes a dip that disappears there), the background itself, the centroids and the pointing;
- the pixels around the star (a local target pixel file when one covers the event, e.g. SHERLOCK's ``tpfs/``; else a
  full-frame-image cutout from TESScut): mean image with the aperture, the neighbours of the TIC and the track of the
  known solar-system objects (SkyBoT), and the out-of-transit minus in-transit image, with our own photometry;
- where the dip is (on or off the target): the sub-pixel centroid of that difference image (local linear trend per
  pixel, 2-D Gaussian fit, frame bootstrap for the error) against the out-of-transit centroid, and the catalogued star
  closest to it;
- the periods allowed by the other epochs of the light curve and the other dips that a period would explain.

Every panel and every online query (TESScut, SkyBoT, TIC, ExoFOP) is optional and isolated: a panel that cannot be
drawn says so and the sheet is still written, and ``single_transit_sheet`` never raises (it returns ``None`` on a
complete failure), so it can be called from a pipeline without risk. The file is written atomically.

Three layers, so that a host pipeline can build its own report with these pages:

- ``prepare_sheet(event, frame, ...) -> SheetInputs``: all the computations and online queries of one event;
- ``draw_sheet(inputs) -> matplotlib Figure``: one landscape page, no I/O (add it to any ``PdfPages``);
- ``single_transit_sheet`` (one event, PDF or PNG) and ``single_transit_report`` (a summary page plus one sheet
  per event in a single PDF, e.g. every MORIARTY event of a SHERLOCK run that passes the vetting).

Input light curve: a ``pandas.DataFrame`` with ``time`` (BTJD) and ``flux`` (normalized), and optionally
``sap_flux``, ``sap_bkg`` (e-/s, summed over the aperture, as in the SPOC files), ``centroid_x``, ``centroid_y``,
``motion_x``, ``motion_y`` and ``sector``. ``frame_from_lightkurve`` builds it from ``lightkurve`` objects.
"""
import logging
import re
import os
import tempfile
from dataclasses import dataclass, field
from typing import Optional

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

from watson.landscape_report import (BAD, BLUE, GOLD, GRID, INFO, INK, MUTED, OK, ORANGE, PAGE_SIZE, TRANSIT_BAND,
                                     report_style)

LOG = logging.getLogger(__name__)
TESS_PIXEL_ARCSEC = 21.0
BTJD_OFFSET = 2457000.0
SKYBOT_URL = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
EXOFOP_TOI_URL = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
EXOFOP_CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
USER_AGENT = "dearwatson-single-transit-sheet"
GREY = INFO

# Default limits of the warnings (MORIARTY calibration: thresholds of the catalogue search and the two vetoes)
LIMITS = {
    "snr_red": 5.0,                  # S/N corrected for red noise
    "shape_dbic": 25.6,              # transit against step / sinusoid / polynomial
    "shape_dbic_soft": 13.2,
    "gap_days": 0.5,                 # distance from the transit to a gap >= 0.5 d or a segment edge
    "background_fraction": (0.5, 1.5),
    "background_p": 0.01,
    "centroid_p": 0.01,
    "motion_depth_fraction": 0.5,
    "ecliptic_deg": 30.0,
    "asteroid_px": 2.0,              # a known object this close to the star during the event: red
    "asteroid_px_soft": 6.0,
    "asteroid_v": 18.0,
    "neighbour_px": 1.5,             # neighbours within this distance and at most this fainter: contamination
    "neighbour_dmag": 3.0,
    "diff_sys_px": 0.15,             # systematic error of the dip centroid (PSF model, cutout astrometry), added in quadrature
    "diff_offset_px": 0.5,           # dip centroid this far from the catalogue position of the target, at >= diff_sigma: red
    "diff_offset_px_soft": 0.25,     # amber
    "diff_sigma": 3.0,
    "diff_min_snr": 5.0,             # below this S/N of the dimming in the difference image the test is not decisive (known on-target dips scatter up to 1.2 px below it)
    "diff_dipole": 0.3,
    "network_threshold": 0.90,       # calibrated network threshold, cadences shorter than network_slow_cadence_s
    "network_threshold_slow": 0.55,  # calibrated network threshold at long cadence (own false-alarm budget)
    "network_slow_cadence_s": 1200.0,
    "diff_far_sigma": 5.0,           # a pixel farther than FAR_PX from the dip, dimming at least this and more than the dip: amber              # negative lobe / peak of the difference image around the dip: image moved
}


@dataclass
class SingleTransitEvent:
    """A characterized single-transit event (the columns of the MORIARTY events/candidates tables)."""
    object_id: str
    t0: float
    duration_h: float
    depth_ppt: float
    depth_err_ppt: float = np.nan
    snr_red: float = np.nan
    shape_dbic: float = np.nan
    max_score: float = np.nan
    background_fraction: float = np.nan
    background_flux_p: float = np.nan
    centroid_p: float = np.nan
    motion_depth_fraction: float = np.nan
    gap_distance_d: float = np.nan
    f_single: float = np.nan
    period: float = np.nan
    period_p16: float = np.nan
    period_p84: float = np.nan
    rp_earth: float = np.nan
    cadence_s: float = np.nan
    selection: str = ""          # a priori rules: 'kept' or the rule that rejected the event
    status: str = ""             # characterization: 'candidate' or the reason it is not
    flags: str = ""
    label: str = ""

    @classmethod
    def from_row(cls, row, **extra):
        """From a row (dict or Series) of a MORIARTY events or candidates table."""
        row = dict(row)
        values = {k: row[k] for k in cls.__dataclass_fields__ if k in row and not _missing(row[k])}
        if "object_id" not in values and "tic" in row:
            values["object_id"] = f"TIC {int(row['tic'])}"
        values.update(extra)
        return cls(**values)


@dataclass
class Star:
    ra: float = np.nan
    dec: float = np.nan
    tmag: float = np.nan
    teff: float = np.nan
    radius: float = np.nan
    mass: float = np.nan
    distance: float = np.nan
    contamination: float = np.nan


def _missing(value):
    try:
        return value is None or (isinstance(value, float) and not np.isfinite(value)) or pd.isna(value)
    except (TypeError, ValueError):
        return False


def _finite(value):
    try:
        return value is not None and np.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _tic(object_id):
    try:
        return int(str(object_id).replace("TIC", "").strip())
    except ValueError:
        return None


# ---------------------------------------------------------------------------------------------- light curves
def frame_from_lightkurve(light_curves):
    """DataFrame of the sheet from one or more ``lightkurve`` SPOC / TESS-SPOC light curves."""
    if not isinstance(light_curves, (list, tuple)):
        light_curves = [light_curves]
    frames = []
    columns = {"sap_flux": "sap_flux", "sap_bkg": "sap_bkg", "centroid_col": "centroid_x",
               "centroid_row": "centroid_y", "pos_corr1": "motion_x", "pos_corr2": "motion_y"}
    for lc in light_curves:
        frame = pd.DataFrame({"time": np.asarray(lc.time.value, float), "flux": _plain(lc.flux)})
        median = np.nanmedian(frame["flux"])
        frame["flux"] = frame["flux"] / median
        for source, target in columns.items():
            if source in lc.colnames:
                frame[target] = _plain(lc[source])
        frame["sector"] = lc.meta.get("SECTOR", np.nan)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True).sort_values("time").reset_index(drop=True)


def _plain(column):
    values = getattr(column, "value", column)
    if hasattr(values, "filled"):
        values = values.filled(np.nan)
    return np.asarray(values, dtype=float)


def _window(frame, t0, half_width):
    return frame.loc[np.abs(frame["time"] - t0) < half_width]


def _binned(x, y, width):
    if len(x) == 0:
        return np.array([]), np.array([])
    edges = np.arange(x.min(), x.max() + width, width)
    index = np.digitize(x, edges)
    xs, ys = [], []
    for i in np.unique(index):
        sel = index == i
        if sel.sum() >= 3:
            xs.append(np.mean(x[sel]))
            ys.append(np.nanmedian(y[sel]))
    return np.array(xs), np.array(ys)


def box_depth(time, flux, t0, duration_d):
    """Depth (relative) and its error of a box at ``t0`` against a linear baseline within 4 half durations."""
    half = duration_d / 2
    near = np.abs(time - t0) < 4 * half
    inside = near & (np.abs(time - t0) < 0.6 * half)
    outside = near & (np.abs(time - t0) > 1.2 * half)
    good = np.isfinite(flux)
    inside &= good
    outside &= good
    if inside.sum() < 3 or outside.sum() < 6:
        return np.nan, np.nan
    fit = np.polyfit(time[outside] - t0, flux[outside], 1)
    base = np.polyval(fit, time - t0)
    residual = flux[outside] / base[outside] - 1
    scatter = 1.4826 * np.nanmedian(np.abs(residual - np.nanmedian(residual)))
    depth = 1 - np.nanmedian(flux[inside] / base[inside])
    return depth, scatter / np.sqrt(inside.sum())


# ---------------------------------------------------------------------------------------------- diagnostics
def background_check(frame, event):
    """Depth in SAP flux and in SAP flux + SAP background, and the background rise over the depth."""
    if not {"sap_flux", "sap_bkg"} <= set(frame.columns):
        return None
    w = _window(frame, event.t0, 3 * event.duration_h / 24)
    t = w["time"].to_numpy()
    sap, bkg = w["sap_flux"].to_numpy(), w["sap_bkg"].to_numpy()
    if np.isfinite(sap).sum() < 10:
        return None
    d = event.duration_h / 24
    sap_depth = box_depth(t, sap, event.t0, d)[0]
    raw_depth = box_depth(t, sap + bkg, event.t0, d)[0]
    median = np.nanmedian(sap)
    inside = np.abs(t - event.t0) < 0.35 * d
    outside = np.abs(t - event.t0) > 0.75 * d
    rise = (np.nanmedian(bkg[inside]) - np.nanmedian(bkg[outside])) / median if inside.any() and outside.any() \
        else np.nan
    return {"sap_depth": sap_depth, "raw_depth": raw_depth, "rise": rise,
            "fraction": rise / sap_depth if _finite(sap_depth) and sap_depth > 0 else np.nan}


def centroid_check(frame, event):
    """Centroid shift during the event against a linear baseline, when the pipeline did not provide ``centroid_p``.

    The scatter is that of duration-long bins out of the event (it includes red noise); returns the smaller
    two-sided p of the two axes and the shifts in pixels.
    """
    from scipy.special import erfc
    w = _window(frame, event.t0, 4 * event.duration_h / 24)
    d = event.duration_h / 24
    result = {}
    for column in ("centroid_x", "centroid_y"):
        if column not in w.columns or np.isfinite(w[column]).sum() < 20:
            continue
        t, y = w["time"].to_numpy(), w[column].to_numpy()
        good = np.isfinite(y)
        t, y = t[good], y[good]
        inside, outside = np.abs(t - event.t0) < 0.4 * d, np.abs(t - event.t0) > 0.8 * d
        if inside.sum() < 3 or outside.sum() < 10:
            continue
        fit = np.polyfit(t[outside] - event.t0, y[outside], 1)
        residual = y - np.polyval(fit, t - event.t0)
        shift = np.mean(residual[inside])
        edges = np.arange(t.min(), t.max() + 0.8 * d, 0.8 * d)
        bins = [residual[outside & (t >= a) & (t < a + 0.8 * d)] for a in edges]
        means = [np.mean(b) for b in bins if len(b) >= 3]
        sigma = np.std(means) if len(means) >= 3 else np.std(residual[outside]) / np.sqrt(inside.sum())
        result[column] = (shift, float(erfc(abs(shift) / max(sigma, 1e-12) / np.sqrt(2))))
    if not result:
        return None
    return {"p": min(v[1] for v in result.values()), "shifts": {k: v[0] for k, v in result.items()}}


def pointing_check(frame, event):
    """Fraction of the depth left when the pointing series are added as regressors (box + linear baseline)."""
    w = _window(frame, event.t0, 4 * event.duration_h / 24)
    if not {"motion_x", "motion_y"} <= set(w.columns):
        return None
    w = w.dropna(subset=["flux", "motion_x", "motion_y"])
    if len(w) < 30:
        return None
    x = (w["time"].to_numpy() - event.t0) * 24
    box = (np.abs(x) < event.duration_h / 2).astype(float)
    base = np.column_stack([np.ones(len(x)), x])
    motion = np.column_stack([w["motion_x"] - w["motion_x"].mean(), w["motion_y"] - w["motion_y"].mean()])
    y = w["flux"].to_numpy()
    plain = np.linalg.lstsq(np.column_stack([base, -box]), y, rcond=None)[0][-1]
    with_motion = np.linalg.lstsq(np.column_stack([base, motion, -box]), y, rcond=None)[0][-1]
    return with_motion / plain if plain > 0 else np.nan


def alternative_models(time_h, flux, duration_h):
    """Box transit and three non-transit explanations of the dip (each with a quadratic baseline).

    Returns {name: (model, bic)} on ``time_h`` (hours from t0). A simplified version of the MORIARTY shape test,
    for display: the ΔBIC printed on the sheet is the one of the pipeline when given.
    """
    good = np.isfinite(flux)
    x, y = time_h[good], flux[good]
    if len(x) < 20:
        return {}
    n = len(x)
    base = np.column_stack([np.ones(n), x, x ** 2])
    out = {}

    def fit(design, name):
        coef, *_ = np.linalg.lstsq(design, y, rcond=None)
        model = design @ coef
        rss = np.sum((y - model) ** 2)
        bic = n * np.log(rss / n) + design.shape[1] * np.log(n)
        full = np.full(len(time_h), np.nan)
        full[good] = model
        out[name] = (full, bic)

    box = (np.abs(x) < duration_h / 2).astype(float)
    fit(np.column_stack([base, -box]), "transit")
    best = None
    for step_at in np.linspace(-2 * duration_h, 2 * duration_h, 33):
        design = np.column_stack([base, (x > step_at).astype(float)])
        coef, *_ = np.linalg.lstsq(design, y, rcond=None)
        rss = np.sum((y - design @ coef) ** 2)
        if best is None or rss < best[0]:
            best = (rss, step_at)
    fit(np.column_stack([base, (x > best[1]).astype(float)]), "step")
    best = None
    for period in np.geomspace(2 * duration_h, 12 * duration_h, 25):
        design = np.column_stack([base, np.sin(2 * np.pi * x / period), np.cos(2 * np.pi * x / period)])
        coef, *_ = np.linalg.lstsq(design, y, rcond=None)
        rss = np.sum((y - design @ coef) ** 2)
        if best is None or rss < best[0]:
            best = (rss, period)
    p = best[1]
    fit(np.column_stack([base, np.sin(2 * np.pi * x / p), np.cos(2 * np.pi * x / p)]), "sinusoid")
    scale = max(np.max(np.abs(x)), 1e-6)
    fit(np.column_stack([(x / scale) ** k for k in range(9)]), "polynomial")
    return out


def period_scan(frame, event, period_min=1.0, period_max=1000.0, n_periods=4000):
    """Periods allowed by the other epochs, and the other dips that a period would explain.

    For every trial period, each other epoch with data is classified by the box depth there: flat (shallower than a
    third of the event depth with an error below a quarter of it) excludes the period; a dip (between half and twice
    the event depth at more than 5 sigma) is a possible further transit. Circular orbits, the event duration at every
    epoch; for display, not a replacement of the period posterior of the characterization.
    """
    t = frame["time"].to_numpy()
    f = frame["flux"].to_numpy()
    good = np.isfinite(f)
    t, f = t[good], f[good]
    if len(t) < 50 or not (_finite(event.depth_ppt) and event.depth_ppt > 0):
        return None
    d = event.duration_h / 24
    depth = event.depth_ppt / 1e3
    step = d / 4
    grid = np.arange(t.min() - d, t.max() + d, step)
    grid = grid[np.searchsorted(t, grid - d / 2) < np.searchsorted(t, grid + d / 2)]   # times with data
    measured = {}
    for x in grid:
        if abs(x - event.t0) < d:
            continue
        measured[round(x / step)] = box_depth(t, f, x, d)
    periods = np.geomspace(period_min, period_max, n_periods)
    status = np.zeros(len(periods), dtype=int)     # 0 allowed, 1 excluded, 2 allowed with a dip at another epoch
    dips = {}
    for i, period in enumerate(periods):
        n_lo = int(np.floor((t.min() - event.t0) / period)) - 1
        n_hi = int(np.ceil((t.max() - event.t0) / period)) + 1
        excluded, dip = False, False
        for n in range(n_lo, n_hi + 1):
            if n == 0:
                continue
            x = event.t0 + n * period
            if x < t.min() - d or x > t.max() + d:
                continue
            key = round(x / step)
            values = [measured.get(key + k) for k in (-1, 0, 1)]
            values = [v for v in values if v is not None and _finite(v[0])]
            if not values:
                continue
            value = max(values, key=lambda v: v[0])
            if value[0] < depth / 3 and value[1] < depth / 4:
                excluded = True
                break
            if depth / 2 < value[0] < 2 * depth and value[0] > 5 * value[1]:
                dip = True
                epoch = round(x / d)                  # one entry per epoch, whatever the period that predicts it
                if epoch not in dips or value[0] > dips[epoch][1][0]:
                    dips[epoch] = (round(x, 2), value)
        status[i] = 1 if excluded else (2 if dip else 0)
    dips = dict(sorted(dips.values()))
    merged = {}
    for time_, value in dips.items():                 # neighbouring epochs of the same dip
        close = [k for k in merged if abs(k - time_) < d]
        if close:
            if value[0] > merged[close[0]][0]:
                merged.pop(close[0])
                merged[time_] = value
        else:
            merged[time_] = value
    return {"periods": periods, "status": status, "dips": merged,
            "allowed_fraction": float(np.mean(status != 1))}


# ---------------------------------------------------------------------------------------------- online
def _get(url, params=None, timeout=30):
    import requests
    response = requests.get(url, params=params, timeout=timeout, headers={"User-Agent": USER_AGENT})
    response.raise_for_status()
    return response.text


def query_star(object_id, timeout=60):
    from astroquery.mast import Catalogs
    tic = _tic(object_id)
    row = Catalogs.query_criteria(catalog="Tic", ID=tic).to_pandas().iloc[0]
    return Star(ra=row["ra"], dec=row["dec"], tmag=row["Tmag"], teff=row["Teff"], radius=row["rad"],
                mass=row["mass"], distance=row["d"], contamination=row.get("contratio", np.nan))


def query_neighbours(star, radius_px=6.0):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from astroquery.mast import Catalogs
    table = Catalogs.query_region(SkyCoord(star.ra, star.dec, unit="deg"), radius=radius_px * TESS_PIXEL_ARCSEC * u.arcsec,
                                  catalog="TIC").to_pandas()
    return table[["ID", "ra", "dec", "Tmag"]]


def query_skybot(star, jd, radius_deg=0.06, timeout=30):
    """Known solar-system objects within ``radius_deg`` at ``jd`` seen from TESS (IMCCE SkyBoT, observer C57)."""
    text = _get(SKYBOT_URL, params={"-ep": f"{jd:.5f}", "-ra": star.ra, "-dec": star.dec, "-rd": radius_deg,
                                    "-mime": "text", "-output": "basic", "-loc": "C57"}, timeout=timeout)
    rows = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) < 6:
            continue
        try:
            rows.append({"name": parts[1], "ra": _sexagesimal(parts[2], hours=True), "dec": _sexagesimal(parts[3]),
                         "v": float(parts[5])})
        except ValueError:
            continue
    return pd.DataFrame(rows)


def _sexagesimal(text, hours=False):
    sign = -1 if text.strip().startswith("-") else 1
    parts = [abs(float(p)) for p in text.replace(":", " ").split()]
    value = parts[0] + parts[1] / 60 + parts[2] / 3600
    return sign * value * (15 if hours else 1)


def query_cutout(star, sector, size=15):
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Tesscut
    hdus = Tesscut.get_cutouts(coordinates=SkyCoord(star.ra, star.dec, unit="deg"), size=size, sector=int(sector))
    if not hdus:
        return None
    hdu = hdus[0]
    data = hdu[1].data
    from astropy.wcs import WCS
    flux = np.asarray(data["FLUX"], float)
    if "FLUX_BKG" in data.columns.names:   # TESScut FLUX is background-subtracted: add it back, we measure our own sky
        flux = flux + np.asarray(data["FLUX_BKG"], float)
    return {"time": np.asarray(data["TIME"], float), "flux": flux,
            "quality": np.asarray(data["QUALITY"], int), "wcs": WCS(hdu[2].header), "sector": int(sector),
            "source": "FFI", "cadence_s": _cadence_s(data["TIME"])}


def _cadence_s(time):
    time = np.asarray(time, float)
    steps = np.diff(time[np.isfinite(time)])
    steps = steps[steps > 0]
    return float(np.median(steps) * 86400) if len(steps) else float("nan")


def pixel_files(paths):
    """
    Index of local target pixel files (a SPOC TPF or a saved TESScut cutout, as SHERLOCK keeps in ``tpfs/``):
    ``[{"path", "sector", "start", "stop"}]`` from their headers only. Files that are not TESS pixel files are skipped.

    :param paths: file paths or directories (every ``*.fits`` / ``*.fits.gz`` inside, not recursive)
    """
    from astropy.io import fits
    files = []
    for path in [paths] if isinstance(paths, str) else list(paths or []):
        if os.path.isdir(path):
            files += sorted(os.path.join(path, n) for n in os.listdir(path) if n.endswith((".fits", ".fits.gz")))
        else:
            files.append(path)
    index = []
    for path in files:
        try:
            with fits.open(path, memmap=True) as hdus:
                header = hdus[1].header
                if "FLUX" not in hdus[1].columns.names or "TIME" not in hdus[1].columns.names:
                    continue
                sector = hdus[0].header.get("SECTOR")
                index.append({"path": path, "sector": int(sector) if sector is not None else None,
                              "start": float(header.get("TSTART", np.nan)), "stop": float(header.get("TSTOP", np.nan))})
        except Exception as error:
            LOG.info(f"single-transit sheet: {path} is not a pixel file ({error})")
    return index


def pixel_file_at(index, t0, sector=None):
    """The entry of ``pixel_files`` that covers ``t0`` (the shortest cadence first: a TPF before an FFI cutout), else
    the one of ``sector``, else ``None``."""
    covering = [e for e in index or [] if _finite(e["start"]) and e["start"] <= t0 <= e["stop"]]
    if not covering and sector is not None:
        covering = [e for e in index or [] if e["sector"] == sector]
    return covering[0] if covering else None


_PIXEL_CACHE = {}
_PIXEL_CACHE_SIZE = 2


def read_pixel_file(path):
    """
    A local target pixel file as the cutout dict of ``query_cutout`` (``source`` "TPF"): time, flux with the background
    added back, quality, WCS (from the aperture extension), sector and cadence. The last files read are kept in memory,
    since the events of one sector share them.
    """
    if path in _PIXEL_CACHE:
        return _PIXEL_CACHE[path]
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(path) as hdus:
        data = hdus[1].data
        flux = np.asarray(data["FLUX"], float)
        if "FLUX_BKG" in data.columns.names:   # SPOC and TESScut FLUX are background-subtracted: add it back
            flux = flux + np.asarray(data["FLUX_BKG"], float)
        sector = hdus[0].header.get("SECTOR")
        cutout = {"time": np.asarray(data["TIME"], float), "flux": flux, "quality": np.asarray(data["QUALITY"], int),
                  "wcs": WCS(hdus[2].header), "sector": int(sector) if sector is not None else None,
                  "source": "TPF", "cadence_s": _cadence_s(data["TIME"])}
    while len(_PIXEL_CACHE) >= _PIXEL_CACHE_SIZE:
        _PIXEL_CACHE.pop(next(iter(_PIXEL_CACHE)))
    _PIXEL_CACHE[path] = cutout
    return cutout


def catalogue_matches(object_id, event, cache_dir=None, timeout=60):
    """TOIs and community TOIs of the star (ExoFOP lists, cached for a day), and whether they explain the event."""
    tic = _tic(object_id)
    cache_dir = cache_dir or os.path.join(os.path.expanduser("~"), ".cache", "dearwatson")
    os.makedirs(cache_dir, exist_ok=True)
    found = []
    for name, url, cols in (("TOI", EXOFOP_TOI_URL, ("TOI", "Epoch (BJD)", "Period (days)", "Duration (hours)")),
                            ("CTOI", EXOFOP_CTOI_URL, ("CTOI", "Transit Epoch (BJD)", "Period (days)",
                                                       "Duration (hrs)"))):
        path = os.path.join(cache_dir, f"exofop_{name.lower()}.csv")
        import time as _time
        if not os.path.exists(path) or _time.time() - os.path.getmtime(path) > 86400:
            text = _get(url, timeout=timeout)
            _atomic_write_text(path, text)
        table = pd.read_csv(path)
        for _, row in table.loc[table["TIC ID"] == tic].iterrows():
            epoch, period, duration = row[cols[1]] - BTJD_OFFSET, row[cols[2]], row[cols[3]]
            offset = event.t0 - epoch
            if _finite(period) and period > 0:
                offset = ((offset + period / 2) % period) - period / 2
            tolerance = max(duration / 24 if _finite(duration) else 0.2, 0.1)
            found.append({"catalogue": name, "id": row[cols[0]], "period": period,
                          "match": bool(abs(offset) < tolerance)})
    return found


def _atomic_write_text(path, text):
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(path), suffix=".tmp")
    with os.fdopen(fd, "w") as handle:
        handle.write(text)
    os.replace(tmp, path)


def _ecliptic_latitude(star):
    from astropy.coordinates import GeocentricTrueEcliptic, SkyCoord
    import astropy.units as u
    return float(SkyCoord(star.ra * u.deg, star.dec * u.deg).transform_to(GeocentricTrueEcliptic()).lat.deg)


# ---------------------------------------------------------------------------------------------- cutout analysis
def cutout_analysis(cutout, event, star):
    """Mean image, in-transit minus out-of-transit image, our own aperture photometry and background."""
    t, cube, q = cutout["time"], cutout["flux"], cutout["quality"]
    d = event.duration_h / 24
    ny, nx = cube.shape[1:]
    try:
        cx, cy = cutout["wcs"].all_world2pix(star.ra, star.dec, 0)
    except Exception:
        cx, cy = (nx - 1) / 2, (ny - 1) / 2
    yy, xx = np.mgrid[:ny, :nx]
    radius = np.hypot(xx - cx, yy - cy)
    aperture = radius < 1.6
    sky = radius > 5
    # frames with the aperture measured (pixels off the detector are NaN in every frame and are ignored)
    # lightkurve default quality mask (175): stray-light and other informative flags do not remove frames
    ok = ((q & 175) == 0) & np.isfinite(t) & np.all(np.isfinite(cube[:, aperture]), axis=1)
    t, cube = t[ok], cube[ok]
    inside = np.abs(t - event.t0) < 0.4 * d
    outside = (np.abs(t - event.t0) > 0.8 * d) & (np.abs(t - event.t0) < 3 * d)
    if inside.sum() < 2 or outside.sum() < 4:
        return None
    background = np.nanmedian(cube[:, sky], axis=1)
    near = np.abs(t - event.t0) < 3 * d
    # A constant sky level (out of transit) by default: a sky estimate that changes during the event, as when an
    # asteroid crosses the sky pixels, would make the same false dip as in the SPOC flux. When the sky itself varies
    # by more than the transit (scattered light), the per-frame sky is the lesser evil.
    star_flux = np.nanmedian(np.nansum(cube[outside][:, aperture], axis=1)) - aperture.sum() * np.nanmedian(
        background[outside])
    # swing of the sky trend (bins of a third of the duration), not of the noise of the per-frame estimate
    tb, sb = _binned(t[near], background[near], max(d / 3, 1.5 * np.nanmedian(np.diff(t))))
    sky_swing = aperture.sum() * (np.nanmax(sb) - np.nanmin(sb)) / max(star_flux, 1e-9) if len(sb) >= 3 else 0.0
    sky_mode = "constant" if sky_swing < event.depth_ppt / 1e3 else "per frame"
    sky_level = np.nanmedian(background[outside]) if sky_mode == "constant" else background
    flux = np.nansum(cube[:, aperture], axis=1) - aperture.sum() * sky_level
    depth, depth_err = box_depth(t[near], flux[near] / np.nanmedian(flux[near]), event.t0, d)
    mean = np.nanmean(cube[outside], axis=0)
    sky_free = cube - background[:, None, None]
    difference = _difference_image(t, sky_free, inside, outside, event.t0)                        # positive: dims
    peak = np.unravel_index(np.nanargmax(np.where(radius < 4, difference, np.nan)), difference.shape)
    location = _try("difference centroid", difference_centroid, t, sky_free, inside, outside, event.t0, (cx, cy))
    return {"mean": mean, "difference": difference, "aperture": aperture, "cx": cx, "cy": cy, "location": location,
            "time": t[near], "flux": flux[near] / np.nanmedian(flux[near]),
            "background": background[near], "depth": depth, "depth_err": depth_err,
            "peak_offset_px": float(np.hypot(peak[1] - cx, peak[0] - cy)), "wcs": cutout["wcs"],
            "sky_mode": sky_mode, "sky_swing": float(sky_swing), "source": cutout.get("source", "FFI"),
            "cadence_s": cutout.get("cadence_s", float("nan")), "sector": cutout.get("sector")}


def _pixel_label(analysis):
    """'TPF 120 s' / 'FFI 600 s' (the pixels the photometry and the images come from)."""
    if not analysis:
        return "pixels"
    source = analysis.get("source", "FFI")
    cadence = analysis.get("cadence_s")
    return f"{source} {cadence:.0f} s" if _finite(cadence) else source


def _difference_image(t, cube, inside, outside, t0):
    """Out-of-transit minus in-transit image, with a linear trend per pixel fitted to the out-of-transit frames."""
    n_out = int(outside.sum())
    a = np.c_[np.ones(n_out), t[outside] - t0]
    flat = cube[outside].reshape(n_out, -1)
    good = np.all(np.isfinite(flat), axis=0)
    coef = np.full((2, flat.shape[1]), np.nan)
    coef[:, good] = np.linalg.lstsq(a, flat[:, good], rcond=None)[0]
    model = (np.c_[np.ones(int(inside.sum())), t[inside] - t0] @ coef).reshape(int(inside.sum()), *cube.shape[1:])
    return np.nanmean(model - cube[inside], axis=0)


def _gauss_centroid(image, guess, radius=4.0):
    """Sub-pixel centroid of an image near ``guess``: 2-D Gaussian plus constant fitted within ``radius`` pixels."""
    from scipy.optimize import curve_fit
    ny, nx = image.shape
    yy, xx = np.mgrid[:ny, :nx]
    sel = (np.hypot(xx - guess[0], yy - guess[1]) < radius) & np.isfinite(image)
    x, y, z = xx[sel].astype(float), yy[sel].astype(float), image[sel]
    k = int(np.argmax(z))

    def model(xy, amp, x0, y0, sigma, c):
        return amp * np.exp(-((xy[0] - x0) ** 2 + (xy[1] - y0) ** 2) / (2 * sigma ** 2)) + c
    p, _ = curve_fit(model, (x, y), z, p0=[z[k] - np.median(z), x[k], y[k], 0.8, np.median(z)],
                     bounds=([0, guess[0] - radius, guess[1] - radius, 0.3, -np.inf],
                             [np.inf, guess[0] + radius, guess[1] + radius, 3.0, np.inf]), maxfev=5000)
    return float(p[1]), float(p[2])


FAR_PX = 2.5                         # pixels from the dip centroid beyond which a stronger dimming is reported


def difference_centroid(t, cube, inside, outside, t0, target, n_boot=60, seed=1):
    """Where the dimming is: centroid of the difference image against the catalogue position of the target.

    The out-of-transit centroid is not the reference: a brighter neighbour pulls it away from the target, while the
    dimming of an on-target transit is centred on the target itself.

    :return: dict with the dip centroid, the out-of-transit centroid and the target position (pixels), the offset from
        the target (pixels), the statistical error of the dip centroid (bootstrap of the in- and out-of-transit frames)
        and the S/N of the dimming in the difference image (sum within 2 pixels of the dip centroid over its bootstrap
        error); the significance is computed by the caller with a systematic floor; ``None`` if the fit fails
    """
    diff = _difference_image(t, cube, inside, outside, t0)
    oot = np.nanmean(cube[outside], axis=0)
    ox, oy = _gauss_centroid(oot, target)
    dx, dy = _gauss_centroid(diff, target)
    rng = np.random.default_rng(seed)
    i_in, i_out = np.flatnonzero(inside), np.flatnonzero(outside)
    boots, sums, images = [], [], []
    ny, nx = diff.shape
    yy, xx = np.mgrid[:ny, :nx]
    near = np.hypot(xx - dx, yy - dy) < 2
    for _ in range(n_boot):
        bi = np.zeros_like(inside); bo = np.zeros_like(outside)
        sel_in, sel_out = rng.choice(i_in, len(i_in)), rng.choice(i_out, len(i_out))
        tt = np.r_[t[sel_in], t[sel_out]]
        cc = np.concatenate([cube[sel_in], cube[sel_out]])
        m_in = np.r_[np.ones(len(sel_in), bool), np.zeros(len(sel_out), bool)]
        d = _difference_image(tt, cc, m_in, ~m_in, t0)
        sums.append(np.nansum(d[near]))
        images.append(d)
        try:
            boots.append(_gauss_centroid(d, target))
        except Exception:
            continue
    boots = np.array(boots)
    offset = float(np.hypot(dx - target[0], dy - target[1]))
    # statistical error of the dip centroid: rms of the bootstrap positions (radial, both axes)
    err = float(np.hypot(*np.nanstd(boots, axis=0))) if len(boots) >= 10 else np.nan
    snr = float(np.nansum(diff[near]) / np.nanstd(sums)) if len(sums) > 2 and np.nanstd(sums) > 0 else np.nan
    # a transit only removes light, so the difference image is positive around the dip; a strong negative lobe next to
    # it means the image moved between the in- and out-of-transit frames and the centroid is not reliable
    around = np.hypot(xx - dx, yy - dy) < 3
    peak = np.nanmax(diff[around]) if around.any() else np.nan
    dipole = float(max(0.0, -np.nanmin(diff[around])) / peak) if _finite(peak) and peak > 0 else np.nan
    # strongest dimming of the whole cutout, in units of the bootstrap scatter of each pixel: the fit only looks near
    # the target, so a source that varies elsewhere, more than the pixels of the dip, is reported for inspection
    far_sig = near_sig = np.nan
    far_xy = (np.nan, np.nan)
    if len(images) > 2:
        with np.errstate(divide="ignore", invalid="ignore"):
            sig_map = diff / np.nanstd(np.array(images), axis=0)
        sig_map[~np.isfinite(sig_map)] = np.nan
        dist = np.hypot(xx - dx, yy - dy)
        far, close = dist > FAR_PX, dist < 2
        if np.isfinite(sig_map[close]).any():
            near_sig = float(np.nanmax(sig_map[close]))
        if np.isfinite(sig_map[far]).any():
            k = np.nanargmax(np.where(far, sig_map, np.nan))
            far_sig, far_xy = float(sig_map.flat[k]), (float(xx.flat[k]), float(yy.flat[k]))
    return {"far_sig": far_sig, "near_sig": near_sig, "far_x": far_xy[0], "far_y": far_xy[1], "dipole": dipole, "x": dx, "y": dy, "oot_x": ox, "oot_y": oy, "target_x": float(target[0]), "target_y": float(target[1]),
            "offset_px": offset, "offset_err_px": err, "offset_oot_px": float(np.hypot(dx - ox, dy - oy)), "snr": snr}


def _closest_star(location, neighbours, wcs, star):
    """(name, Tmag, distance in pixels) of the catalogued star closest to the difference centroid."""
    best = ("target", star.tmag, float(np.hypot(location["x"] - location["target_x"], location["y"] - location["target_y"])))
    if neighbours is None or wcs is None:
        return best
    for _, n in neighbours.iterrows():
        try:
            x, y = wcs.all_world2pix(n["ra"], n["dec"], 0)
        except Exception:
            continue
        d = float(np.hypot(location["x"] - x, location["y"] - y))
        if d < best[2] and n.get("sep_px", 1) > 0.3:
            best = (f"TIC {int(n['ID'])}" if "ID" in n and _finite(n["ID"]) else "neighbour", n.get("Tmag", np.nan), d)
    return best


# ---------------------------------------------------------------------------------------------- warnings
@dataclass
class Chip:
    title: str
    value: str
    color: str
    note: str = ""
    short: str = ""          # value for the summary table


def _chip_snr(event, limits):
    if not _finite(event.snr_red):
        return Chip("S/N red", "-", GREY)
    return Chip("S/N red", f"{event.snr_red:.1f}", OK if event.snr_red >= limits["snr_red"] else BAD,
                f"min {limits['snr_red']:g}")


def _chip_shape(event, limits):
    v = event.shape_dbic
    if not _finite(v):
        return Chip("Shape ΔBIC", "-", GREY)
    color = OK if v >= limits["shape_dbic"] else (GOLD if v >= limits["shape_dbic_soft"] else BAD)
    return Chip("Shape ΔBIC", f"{v:.0f}", color, "vs step/sine/poly")


def _chip_gap(event, frame, limits):
    v = event.gap_distance_d
    if not _finite(v):
        v = _gap_distance(frame, event)
    if not _finite(v):
        return Chip("Gap distance", "-", GREY)
    color = BAD if v < limits["gap_days"] else (GOLD if v < 2 * limits["gap_days"] else OK)
    return Chip("Gap distance", f"{v:.2f} d", color, "ramps after gaps")


def _gap_distance(frame, event, min_gap=0.5):
    t = np.sort(frame["time"].to_numpy())
    if len(t) < 2:
        return np.nan
    gaps = np.where(np.diff(t) >= min_gap)[0]
    edges = np.concatenate([[t[0]], t[gaps], t[gaps + 1], [t[-1]]])
    half = event.duration_h / 48
    return float(max(np.min(np.abs(edges - event.t0)) - half, 0.0))


def _chip_background(event, check, limits):
    lo, hi = limits["background_fraction"]
    fraction = event.background_fraction
    if not _finite(fraction) and check:
        fraction = check["fraction"]
    p = event.background_flux_p
    raw_note = ""
    raw_kills = False
    if check and _finite(check["sap_depth"]) and check["sap_depth"] > 0 and _finite(check["raw_depth"]):
        ratio = check["raw_depth"] / check["sap_depth"]
        raw_note = f"bkg added back: {100 * ratio:.0f}% left"
        lo_, hi_ = limits["background_fraction"]
        # adding the background back only proves an over-subtraction when the background change matches the dip
        raw_kills = ratio < 0.3 and _finite(check["fraction"]) and lo_ < check["fraction"] < hi_
        if abs(ratio) > 2:
            raw_note = "background varies strongly"
    if not _finite(fraction):
        return Chip("Background", "-", GREY, raw_note)
    clear = _finite(p) and p < limits["background_p"]
    in_window = lo < fraction < hi
    # red only for the calibrated veto of MORIARTY (fraction in the window with a clear background change); the
    # background-added-back test is an optional check, amber
    if in_window and clear:
        color = BAD
    elif in_window or (clear and fraction > 0) or raw_kills:
        color = GOLD
    else:
        color = OK
    note = raw_note or (f"p {p:.0e}" if _finite(p) else "asteroids, scattered light")
    return Chip("Background", f"{fraction:.2f} × depth", color, note, f"{fraction:.2f}")


def _chip_centroid(event, limits, frame=None):
    p, note = event.centroid_p, "or a diluted aperture"
    if not _finite(p) and frame is not None:
        check = _try("centroid check", centroid_check, frame, event)
        p, note = (check["p"], "measured by the sheet") if check else (np.nan, note)
    if not _finite(p):
        return Chip("Centroids", "-", GREY)
    color = GOLD if p < limits["centroid_p"] else OK
    return Chip("Centroids", f"p {p:.2g}", color, note)


def _chip_motion(event, limits, frame=None):
    v, note = event.motion_depth_fraction, "after regression"
    if not _finite(v) and frame is not None:
        v = _try("pointing check", pointing_check, frame, event)
        note = "measured by the sheet"
    if not _finite(v):
        return Chip("Pointing", "-", GREY)
    color = BAD if v < limits["motion_depth_fraction"] else (GOLD if v < 0.8 else OK)
    return Chip("Pointing", f"{100 * v:.0f}% depth left", color, note, f"{100 * v:.0f}%")


def _chip_asteroids(star, objects, limits, track=None):
    if objects is None and not _finite(star.ra):
        return Chip("Asteroids", "-", GREY)
    beta = _ecliptic_latitude(star) if _finite(star.ra) else np.nan
    note = f"ecliptic latitude {beta:.0f}°" if _finite(beta) else ""
    if objects is None:
        color = GOLD if _finite(beta) and abs(beta) < limits["ecliptic_deg"] else GREY
        return Chip("Asteroids", "not queried", color, note)
    if objects.empty:
        return Chip("Asteroids", "none known", OK, note)
    objects = objects.copy()
    if track:   # closest approach during the transit, when the track was queried
        objects["sep_px"] = [track.get(n, {}).get("min_sep_px", s) if _finite(track.get(n, {}).get("min_sep_px"))
                             else s for n, s in zip(objects["name"], objects["sep_px"])]
    bright = objects.loc[objects["v"] < limits["asteroid_v"]]
    best = (bright if len(bright) else objects).sort_values("sep_px").iloc[0]
    # an object crossing the aperture or the background pixels next to it makes a dip or a bump
    color = BAD if best.sep_px < limits["asteroid_px_soft"] and best.v < limits["asteroid_v"] else \
        (GOLD if best.sep_px < 2 * limits["asteroid_px_soft"] and best.v < limits["asteroid_v"] else OK)
    return Chip("Asteroids", f"{best['name']} V{best.v:.1f}, {best.sep_px:.1f} px", color, note,
                f"V{best.v:.0f} {best.sep_px:.1f}px")


def _chip_neighbours(star, neighbours, limits):
    if neighbours is None:
        return Chip("Neighbours", "not queried", GREY)
    others = neighbours.loc[neighbours["sep_px"] > 0.05]
    close = others.loc[(others["sep_px"] < limits["neighbour_px"]) &
                       (others["Tmag"] < (star.tmag if _finite(star.tmag) else 99) + limits["neighbour_dmag"])]
    if close.empty:
        return Chip("Neighbours", f"none < {limits['neighbour_px']:g} px", OK, f"{len(others)} within 6 px", "none")
    best = close.sort_values("Tmag").iloc[0]
    return Chip("Neighbours", f"{len(close)} close, ΔT {best.Tmag - star.tmag:+.1f}", GOLD,
                f"nearest {best.sep_px:.1f} px", f"ΔT {best.Tmag - star.tmag:+.1f}")


def _chip_ffi(analysis):
    if analysis is None or not _finite(analysis.get("depth")):
        return Chip("Pixel photometry", "-", GREY)
    return Chip("Pixel photometry", f"{1e3 * analysis['depth']:.2f} ppt", OK, f"own photometry ({_pixel_label(analysis)})")


def _chip_ffi_depth(analysis, event):
    chip = _chip_ffi(analysis)
    if analysis is None or not _finite(analysis["depth"]):
        return chip
    ratio = analysis["depth"] / (event.depth_ppt / 1e3)
    if analysis.get("sky_mode") == "per frame":
        chip.value += f" ({100 * ratio:.0f}%)"
        chip.short = f"{100 * ratio:.0f}% (sky var.)"
        chip.color = OK if 0.6 <= ratio <= 1.5 and chip.color == OK else GOLD
        chip.note = f"per-frame sky (sky swings > dip; {_pixel_label(analysis)})"
        return chip
    if ratio > 2:
        chip.color = GOLD
    elif ratio < 0.3 and chip.color == OK:
        chip.color = BAD
    elif ratio < 0.6 and chip.color == OK:
        chip.color = GOLD
    chip.value += f" ({100 * ratio:.0f}%)"
    chip.short = f"{100 * ratio:.0f}%"
    return chip


def _chip_location(analysis, neighbours, star, limits):
    title = "Dip location"
    loc = analysis.get("location") if analysis else None
    if loc is None or not _finite(loc["offset_px"]):
        return Chip(title, "-", GREY, "difference image not fitted", "-")
    off, snr = loc["offset_px"], loc["snr"]
    err = float(np.hypot(loc["offset_err_px"], limits["diff_sys_px"])) if _finite(loc["offset_err_px"]) else np.nan
    sig = off / err if _finite(err) and err > 0 else np.nan
    loc["sigma"], loc["err_total_px"] = sig, err
    name, tmag, dist = _closest_star(loc, neighbours, analysis.get("wcs"), star)
    value = f"{off:.2f}±{err:.2f} px off"
    note = (f"{sig:.0f}σ · " if _finite(sig) else "") + ("on target" if name == "target" else
                                                     f"{name.replace('TIC ', '')} T{tmag:.1f}")
    if _finite(snr) and snr < limits["diff_min_snr"]:
        return Chip(title, value, GREY, f"S/N {snr:.1f}: not decisive", "weak")
    dipole = loc.get("dipole", np.nan)
    if _finite(dipole) and dipole >= limits["diff_dipole"]:
        return Chip(title, value, GOLD, f"image moved (negative lobe {dipole:.0%}): check by eye", "image moved")
    significant = _finite(sig) and sig >= limits["diff_sigma"]
    if significant and off >= limits["diff_offset_px"]:
        color = BAD
    elif (significant and off >= limits["diff_offset_px_soft"]) or (name != "target" and significant):
        color = GOLD
    else:
        color = OK
    far, near = loc.get("far_sig", np.nan), loc.get("near_sig", np.nan)
    if color == OK and _finite(far) and far >= limits["diff_far_sigma"] and (not _finite(near) or far >= near):
        d = float(np.hypot(loc["far_x"] - loc["x"], loc["far_y"] - loc["y"]))
        return Chip(title, value, GOLD, f"stronger dimming {d:.0f} px away ({far:.0f}σ vs {near:.0f}σ)", "elsewhere")
    short = "on target" if color == OK else (f"off {off:.1f} px" + ("" if name == "target" else f" ({name})"))
    return Chip(title, value, color, note, short)


def _chip_catalogues(matches):
    if matches is None:
        return Chip("TOI / CTOI", "not queried", GREY)
    if not matches:
        return Chip("TOI / CTOI", "none", OK, "new signal")
    hit = [m for m in matches if m["match"]]
    names = ", ".join(f"{m['catalogue']} {m['id']}" for m in (hit or matches)[:2])
    return Chip("TOI / CTOI", names, BLUE, "explains this event" if hit else "another signal",
                "this event" if hit else "other")


def _chip_periods(scan):
    if scan is None:
        return Chip("Other epochs", "-", GREY)
    n = len(scan["dips"])
    color = BLUE if n else OK
    return Chip("Other epochs", f"{100 * scan['allowed_fraction']:.0f}% P allowed", color,
                f"{n} other dips" if n else "no other dip", f"{n} dips" if n else "none")


# Mandatory filters of MORIARTY (a failure is red); every other check is optional and at most amber, its note saying
# when the warning is strong (user decision, 2026-12-07).
MANDATORY = ("Rules", "S/N red", "Shape ΔBIC", "Gap distance", "Background")


def _chip_network(event, limits):
    if not _finite(event.max_score):
        return Chip("Network", "-", GREY)
    slow = _finite(event.cadence_s) and event.cadence_s >= limits["network_slow_cadence_s"]
    threshold = limits["network_threshold_slow" if slow else "network_threshold"]
    return Chip("Network", f"{event.max_score:.2f}", OK if event.max_score >= threshold else GOLD,
                f"calibrated {threshold:g}", f"{event.max_score:.2f}")


def _chip_rules(event):
    selection, status = (event.selection or "").strip(), (event.status or "").strip()
    if not selection and not status:
        return Chip("Rules", "-", GREY)
    if selection and selection != "kept":
        return Chip("Rules", selection.replace("_", " "), BAD, "a priori rules", _short(selection, 11))
    if status and status != "candidate":
        return Chip("Rules", status.replace("_", " "), BAD, "characterization", _short(status, 11))
    return Chip("Rules", "passed", OK, "a priori rules, fit", "passed")


def apply_policy(chips):
    """Red only for the mandatory filters: a red optional check becomes amber with a 'strong' note."""
    out = []
    for chip in chips:
        if chip.color == BAD and chip.title not in MANDATORY:
            chip = Chip(chip.title, chip.value, GOLD, f"strong: {chip.note}" if chip.note else "strong", chip.short)
        out.append(chip)
    return out


def build_chips(event, star, frame, check, objects, neighbours, analysis, matches, scan, limits, track=None):
    return apply_policy([_chip_network(event, limits), _chip_rules(event),
            _chip_snr(event, limits), _chip_shape(event, limits), _chip_gap(event, frame, limits),
            _chip_background(event, check, limits), _chip_centroid(event, limits, frame), _chip_motion(event, limits, frame),
            _chip_asteroids(star, objects, limits, track), _chip_neighbours(star, neighbours, limits),
            _chip_ffi_depth(analysis, event), _chip_location(analysis, neighbours, star, limits),
            _chip_catalogues(matches), _chip_periods(scan)])


# ---------------------------------------------------------------------------------------------- drawing
def _panel(fig, rect, title, draw, *args):
    ax = fig.add_axes(rect)
    try:
        draw(ax, *args)
    except Exception as error:   # a panel never breaks the sheet
        LOG.warning(f"single-transit sheet panel '{title}' failed: {error}")
        ax.cla()
        ax.axis("off")
        ax.text(.5, .5, f"{title}: not available", ha="center", va="center", color=MUTED, fontsize=7,
                transform=ax.transAxes)
        return ax
    ax.set_title(title, loc="left", pad=3)
    return ax


def _unavailable(ax, text):
    ax.axis("off")
    ax.text(.5, .5, text, ha="center", va="center", color=MUTED, fontsize=7, transform=ax.transAxes)


def _band(ax, event, hours=True):
    half = event.duration_h / 2 if hours else event.duration_h / 48
    ax.axvspan(-half, half, color=TRANSIT_BAND, alpha=.5, lw=0)


# Column labels of the summary table, short enough for one column per chip
SHORT_TITLES = {"Shape ΔBIC": "Shape", "Gap distance": "Gaps", "Background": "Backgr.", "Centroids": "Centr.",
                "Pointing": "Pointing", "Asteroids": "Asteroids", "Neighbours": "Neighb.", "Pixel photometry": "Pixel phot.",
                "Dip location": "Location", "TOI / CTOI": "TOI/CTOI", "Other epochs": "Epochs"}


def draw_chips(fig, chips, y=0.835, height=0.075):
    n = len(chips)
    width = 0.94 / n
    scale = min(1.0, 12.0 / max(n, 1))           # the fonts shrink when more than 12 chips share the row
    chars = max(8, int(width * 270 / scale))      # characters that fit in a chip at the note font size
    for i, chip in enumerate(chips):
        x = 0.03 + i * width
        fig.add_artist(FancyBboxPatch((x + 0.002, y), width - 0.006, height, boxstyle="round,pad=0,rounding_size=0.006",
                                      transform=fig.transFigure, facecolor=chip.color, edgecolor="none", alpha=.92))
        title = chip.title if len(chip.title) <= int(chars * .62) else SHORT_TITLES.get(chip.title, chip.title)
        fig.text(x + 0.006, y + height - 0.017, _short(title, int(chars * .62)), fontsize=6.4 * scale,
                 color="white", fontweight="bold")
        fig.text(x + 0.006, y + height - 0.040, _short(chip.value, int(chars * .85)), fontsize=5.6 * scale,
                 color="white")
        if chip.note:
            fig.text(x + 0.006, y + 0.008, _short(chip.note, chars), fontsize=5.0 * scale, color="white", alpha=.9)


def _draw_segment(ax, frame, event):
    sector = frame.loc[np.abs(frame["time"] - event.t0) < 0.01, "sector"]
    if len(sector) and _finite(sector.iloc[0]) and frame["sector"].notna().any():
        w = frame.loc[frame["sector"] == sector.iloc[0]]
    else:
        w = _window(frame, event.t0, 15)
    t, f = w["time"].to_numpy(), w["flux"].to_numpy()
    ax.plot(t, f, ".", ms=.8, color=GRID)
    xb, yb = _binned(t, f, 1 / 24)
    ax.plot(xb, yb, ".", ms=2, color=INK)
    ax.axvline(event.t0, color=BAD, lw=.8, alpha=.7)
    lo, hi = np.nanpercentile(f, [0.5, 99.5])
    pad = max(hi - lo, 3 * event.depth_ppt / 1e3) * 0.25
    ax.set_ylim(min(lo, 1 - 1.5 * event.depth_ppt / 1e3) - pad, hi + pad)
    ax.set_xlabel("BTJD")
    ax.set_ylabel("flux")


def _draw_zoom(ax, frame, event):
    half = max(3 * event.duration_h, 6.0)
    w = _window(frame, event.t0, half / 24)
    x = (w["time"].to_numpy() - event.t0) * 24
    f = w["flux"].to_numpy()
    _band(ax, event)
    ax.plot(x, f, ".", ms=1.2, color=MUTED, alpha=.6)
    xb, yb = _binned(x, f, max(event.duration_h / 6, 0.25))
    ax.plot(xb, yb, "o", ms=2.5, color=INK)
    models = alternative_models(x, f, event.duration_h)
    styles = {"transit": (BAD, "-", 1.4), "step": (BLUE, "--", .9), "sinusoid": (ORANGE, "--", .9),
              "polynomial": (GOLD, ":", 1.1)}
    if models:
        reference = models["transit"][1]
        order = np.argsort(x)
        for name, (model, bic) in models.items():
            color, ls, lw = styles[name]
            delta = bic - reference
            label = name if name == "transit" else \
                (f"{name}: transit better by ΔBIC {delta:.0f}" if delta > 0 else f"{name}: BETTER than transit by {-delta:.0f}")
            ax.plot(x[order], model[order], ls, color=color, lw=lw, label=label)
        ax.legend(fontsize=5.5, frameon=False, loc="lower left", ncol=2)
    ax.set_xlabel("hours from t0")
    ax.set_ylabel("flux")


def _draw_background_undo(ax, frame, event, check):
    if check is None:
        _unavailable(ax, "no SAP flux / background in the light curve")
        return
    w = _window(frame, event.t0, max(3 * event.duration_h, 6.0) / 24)
    x = (w["time"].to_numpy() - event.t0) * 24
    sap, bkg = w["sap_flux"].to_numpy(), w["sap_bkg"].to_numpy()
    _band(ax, event)
    for y, color, label in ((sap / np.nanmedian(sap), INK, f"SPOC SAP (dip {1e3 * check['sap_depth']:.2f} ppt)"),
                            ((sap + bkg) / np.nanmedian(sap + bkg), BAD,
                             f"SAP + background (dip {1e3 * check['raw_depth']:.2f} ppt)")):
        xb, yb = _binned(x, y, max(event.duration_h / 8, 0.2))
        ax.plot(x, y, ".", ms=.8, color=color, alpha=.25)
        ax.plot(xb, yb, "-o", ms=1.8, lw=.8, color=color, label=label)
    ax.legend(fontsize=5.5, frameon=False, loc="lower left")
    ax.set_xlabel("hours from t0")


def _draw_series(ax, frame, event, columns, labels, ylabel):
    w = _window(frame, event.t0, max(3 * event.duration_h, 6.0) / 24)
    present = [c for c in columns if c in w.columns and np.isfinite(w[c]).sum() > 5]
    if not present:
        _unavailable(ax, f"no {ylabel}")
        return
    x = (w["time"].to_numpy() - event.t0) * 24
    _band(ax, event)
    for c, color in zip(present, (BLUE, ORANGE)):
        y = w[c].to_numpy()
        y = y - np.nanmedian(y)
        xb, yb = _binned(x, y, max(event.duration_h / 8, 0.2))
        ax.plot(xb, yb, "-", lw=.9, color=color, label=labels[columns.index(c)])
    ax.legend(fontsize=5.5, frameon=False, loc="upper left", ncol=2)
    ax.set_ylabel(ylabel, fontsize=6)
    ax.tick_params(labelsize=5.5)


def _draw_background(ax, frame, event):
    w = _window(frame, event.t0, max(3 * event.duration_h, 6.0) / 24)
    if "sap_bkg" not in w.columns or np.isfinite(w["sap_bkg"]).sum() < 5:
        _unavailable(ax, "no background")
        return
    x = (w["time"].to_numpy() - event.t0) * 24
    median_flux = np.nanmedian(w["sap_flux"]) if "sap_flux" in w.columns else np.nan
    y = (w["sap_bkg"] - np.nanmedian(w["sap_bkg"])).to_numpy() / median_flux * 1e3 if _finite(median_flux) \
        else w["sap_bkg"].to_numpy()
    _band(ax, event)
    ax.plot(x, y, ".", ms=1.2, color=ORANGE)
    ax.axhline(event.depth_ppt, color=BAD, lw=.6, ls=":")
    ax.text(0.99, 0.92, "red line: transit depth", transform=ax.transAxes, ha="right", fontsize=5.3, color=BAD)
    ax.set_ylabel("background / flux (ppt)", fontsize=6)
    ax.tick_params(labelsize=5.5)


def _draw_score(ax, score, event):
    if score is None:
        _unavailable(ax, "network score not given")
        return
    t, s = np.asarray(score[0], float), np.asarray(score[1], float)
    sel = np.abs(t - event.t0) < max(3 * event.duration_h, 12) / 24
    _band(ax, event)
    ax.plot((t[sel] - event.t0) * 24, s[sel], "-", color=BLUE, lw=1)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("hours from t0")


def _draw_image(ax, analysis, kind, star, neighbours, objects_track):
    if analysis is None:
        _unavailable(ax, "no full-frame-image cutout")
        return
    image = analysis[kind]
    if kind == "mean":
        ax.imshow(np.log10(np.clip(image, np.nanpercentile(image, 5), None)), origin="lower", cmap="gray_r")
    else:
        v = np.nanpercentile(np.abs(image), 99)
        ax.imshow(image, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v)
    ax.contour(analysis["aperture"].astype(float), [0.5], colors=[BAD], linewidths=.8)
    ax.plot(analysis["cx"], analysis["cy"], "+", color=BAD, ms=9, mew=1.2)
    wcs = analysis["wcs"]
    loc = analysis.get("location")
    if kind == "difference" and loc is not None:
        ax.plot(loc["x"], loc["y"], "x", color="#16a34a", ms=9, mew=1.8)
    if neighbours is not None:
        for _, n in neighbours.iterrows():
            try:
                x, y = wcs.all_world2pix(n["ra"], n["dec"], 0)
            except Exception:
                continue
            size = max(2, 9 - (n["Tmag"] - (star.tmag if _finite(star.tmag) else n["Tmag"])))
            ax.plot(x, y, "o", mfc="none", mec=GOLD, ms=size, mew=.7)
    if objects_track is not None:
        for name, track in objects_track.items():
            try:
                xs, ys = wcs.all_world2pix(track["ra"], track["dec"], 0)
            except Exception:
                continue
            ax.plot(xs, ys, "-", color="#16a085", lw=1.2)
            ax.annotate("", xy=(xs[-1], ys[-1]), xytext=(xs[-2], ys[-2]),
                        arrowprops=dict(arrowstyle="->", color="#16a085", lw=1.2))
            ax.text(xs[-1], ys[-1], f" {name}", color="#16a085", fontsize=5.5)
    ny, nx = image.shape
    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(-0.5, ny - 0.5)
    ax.set_xticks([])
    ax.set_yticks([])


def _draw_ffi_curve(ax, analysis, event):
    if analysis is None:
        _unavailable(ax, "no full-frame-image cutout")
        return
    x = (analysis["time"] - event.t0) * 24
    _band(ax, event)
    ax.plot(x, analysis["flux"], "o-", ms=2, lw=.6, color=INK, label=f"own aperture, {analysis.get('sky_mode', 'constant')} sky ({1e3 * analysis['depth']:.2f} ppt)")
    b = analysis["background"]
    scale = np.nanstd(analysis["flux"]) / max(np.nanstd(b), 1e-9)
    ax.plot(x, 1 + (b - np.nanmedian(b)) * scale, "-", lw=.8, color=ORANGE, alpha=.8, label="sky pixels (scaled)")
    ax.legend(fontsize=5.5, frameon=False, loc="lower left")
    ax.set_xlabel("hours from t0")


def _draw_periods(ax, scan, event):
    if scan is None:
        _unavailable(ax, "periods not computed")
        return
    p, s = scan["periods"], scan["status"]
    colors = np.where(s == 1, GRID, np.where(s == 2, BLUE, OK))
    ax.scatter(p, np.ones_like(p), c=colors, marker="|", s=250, linewidths=1.2)
    ax.set_xscale("log")
    ax.set_yticks([])
    ax.set_xlabel("period (d)")
    ax.set_xlim(p.min(), p.max())
    if _finite(event.period_p16) and _finite(event.period_p84):
        ax.axvspan(event.period_p16, event.period_p84, color=GOLD, alpha=.15, lw=0)
    ax.text(0.0, -1.5, "green allowed · grey excluded by a flat epoch · blue predicts another dip"
            + ("\ngold: period range from the duration" if _finite(event.period_p16) else ""),
            transform=ax.transAxes, fontsize=5.3, color=MUTED, va="top")
    if scan["dips"]:
        dips = sorted(scan["dips"].items(), key=lambda kv: -kv[1][0] / kv[1][1])[:4]
        text = f"{len(scan['dips'])} other dips; strongest: " + ", ".join(
            f"{t:.2f} ({1e3 * v[0]:.1f}±{1e3 * v[1]:.1f} ppt)" for t, v in dips)
        ax.text(0.0, -2.9, text, transform=ax.transAxes, fontsize=5.3, color=BLUE, va="top", wrap=True)


def _text_block(fig, event, star, check, analysis, matches):
    lines = [f"t0 {event.t0:.4f} BTJD · duration {event.duration_h:.2f} h · depth {event.depth_ppt:.2f}"
             + (f" ± {event.depth_err_ppt:.2f}" if _finite(event.depth_err_ppt) else "") + " ppt"
             + (f" · Rp {event.rp_earth:.2f} R⊕" if _finite(event.rp_earth) else "")
             + (f" · cadence {event.cadence_s:.0f} s" if _finite(event.cadence_s) else "")
             + (f" · network {event.max_score:.2f}" if _finite(event.max_score) else ""),
             "star: " + " · ".join(x for x in [
                 f"Tmag {star.tmag:.2f}" if _finite(star.tmag) else "",
                 f"Teff {star.teff:.0f} K" if _finite(star.teff) else "",
                 f"R {star.radius:.2f} R☉" if _finite(star.radius) else "",
                 f"M {star.mass:.2f} M☉" if _finite(star.mass) else "",
                 f"d {star.distance:.0f} pc" if _finite(star.distance) else "",
                 f"contamination {star.contamination:.3f}" if _finite(star.contamination) else ""] if x)]
    if _finite(event.period_p16):
        lines.append(f"period from the duration: {event.period_p16:.0f}–{event.period_p84:.0f} d"
                     + (f" · f_single {event.f_single:.2f}" if _finite(event.f_single) else ""))
    if event.flags:
        lines.append(f"pipeline flags: {event.flags}")
    if event.label:
        lines.append(event.label)
    fig.text(0.03, 0.795, "\n".join(lines), fontsize=6.3, color=INK, va="top", linespacing=1.4)


@dataclass
class SheetInputs:
    """Everything a page needs, computed once (``prepare_sheet``) and drawn without I/O (``draw_sheet``)."""
    event: SingleTransitEvent
    frame: pd.DataFrame
    star: Star = field(default_factory=Star)
    score: Optional[tuple] = None
    check: Optional[dict] = None
    analysis: Optional[dict] = None
    neighbours: Optional[pd.DataFrame] = None
    objects: Optional[pd.DataFrame] = None
    track: Optional[dict] = None
    matches: Optional[list] = None
    scan: Optional[dict] = None


def draw_sheet(inputs, limits=None, page_note=None, header=True):
    """The ``Figure`` of one sheet from prepared inputs (no I/O). A host report (e.g. SHERLOCK) adds it as a page or,
    with ``header=False`` (no title line: the host draws its own header, logo and target information), as an image
    in its own page (``figure_image``)."""
    limits = {**LIMITS, **(limits or {})}
    i = inputs
    event, frame, star = i.event, i.frame, i.star
    with matplotlib.rc_context(report_style()):
        fig = Figure(figsize=PAGE_SIZE)
        if header:
            fig.text(.03, .962, f"Single-transit vetting sheet · {event.object_id}", fontsize=12.5, fontweight="bold",
                     color=INK)
            fig.text(.97, .962, f"t0 {event.t0:.3f} BTJD" + (f" · {page_note}" if page_note else ""), fontsize=8,
                     color=MUTED, ha="right")
            fig.add_artist(Line2D([.03, .97], [.93, .93], color=GRID, lw=.8))
        draw_chips(fig, chips_of(i, limits))
        _text_block(fig, event, star, i.check, i.analysis, i.matches)
        _panel(fig, [.05, .56, .58, .14], "Segment (1-h bins)", _draw_segment, frame, event)
        _panel(fig, [.70, .56, .27, .14], "Network score", _draw_score, i.score, event)
        _panel(fig, [.05, .30, .28, .19], "Event: box transit and non-transit alternatives", _draw_zoom, frame, event)
        _panel(fig, [.38, .30, .25, .19], "Background added back", _draw_background_undo, frame, event, i.check)
        _panel(fig, [.70, .445, .27, .045], "Background", _draw_background, frame, event)
        _panel(fig, [.70, .355, .27, .045], "Centroids", _draw_series, frame, event, ["centroid_x", "centroid_y"],
               ["column", "row"], "px")
        _panel(fig, [.70, .265, .27, .045], "Pointing", _draw_series, frame, event, ["motion_x", "motion_y"],
               ["x", "y"], "px")
        _panel(fig, [.03, .04, .15, .19], f"{_pixel_label(i.analysis)} mean image", _draw_image, i.analysis, "mean", star, i.neighbours,
               i.track)
        _panel(fig, [.19, .04, .15, .19], "Out minus in (x: dip)", _draw_image, i.analysis,
               "difference", star, i.neighbours, i.track)
        _panel(fig, [.38, .06, .25, .17], f"Own photometry ({_pixel_label(i.analysis)})", _draw_ffi_curve, i.analysis, event)
        _panel(fig, [.70, .16, .27, .035], "Periods allowed by the other epochs", _draw_periods, i.scan, event)
        fig.text(.97, .012, "green: nothing to report · red: a mandatory filter fails · amber: an optional check warns or "
                 "the network is below its threshold · grey: not measured · blue: information", fontsize=5.5, color=MUTED, ha="right")
    return fig


def chips_of(inputs, limits=None):
    limits = {**LIMITS, **(limits or {})}
    i = inputs
    return build_chips(i.event, i.star, i.frame, i.check, i.objects, i.neighbours, i.analysis, i.matches, i.scan,
                       limits, i.track)


# ---------------------------------------------------------------------------------------------- preparation
def prepare_sheet(event, frame, star=None, score=None, online=True, cutout=None, neighbours=None,
                  period_range=(1.0, 1000.0), timeout=30, cache_dir=None, pixels=None):
    """Compute the inputs of one sheet. Never raises: what cannot be computed stays ``None``.

    ``star`` and ``neighbours`` can be passed when already known (a report computes them once per star).
    ``pixels``: local target pixel files (paths, directories or a ``pixel_files`` index); the one covering the event is
    used for the pixel panels and cards, and TESScut (online) only when none covers it. ``cutout`` overrides both.
    """
    if not isinstance(event, SingleTransitEvent):
        event = SingleTransitEvent.from_row(event)
    frame = frame.sort_values("time").reset_index(drop=True)
    star = star or Star()
    if online:
        _mast_timeout(timeout * 4)
    if online and not _finite(star.ra):
        star = _try("TIC star", query_star, event.object_id) or star
    inputs = SheetInputs(event=event, frame=frame, star=star, score=score, neighbours=neighbours)
    inputs.check = _try("background check", background_check, frame, event)
    inputs.scan = _try("period scan", period_scan, frame, event, *period_range)
    if online and _finite(star.ra):
        if inputs.neighbours is None:
            inputs.neighbours = _try("TIC neighbours", lambda: _with_separation(query_neighbours(star), star))
        jd = event.t0 + BTJD_OFFSET
        inputs.objects = _try("SkyBoT", lambda: _with_separation(query_skybot(star, jd, 0.06, timeout), star))
        if inputs.objects is not None and len(inputs.objects):
            inputs.track = _try("SkyBoT track", _tracks, star, inputs.objects, event, timeout)
        inputs.matches = _try("ExoFOP", catalogue_matches, event.object_id, event, cache_dir, timeout)
    if cutout is None and pixels:
        index = pixels if isinstance(pixels, list) and pixels and isinstance(pixels[0], dict) else \
            _try("pixel files", pixel_files, pixels)
        entry = pixel_file_at(index, event.t0, _sector_at(frame, event.t0))
        if entry is not None:
            cutout = _try("pixel file", read_pixel_file, entry["path"])
    if cutout is None and online and _finite(star.ra):
        sector = _sector_at(frame, event.t0)
        if sector is not None:
            cutout = _try("TESScut", query_cutout, star, sector)
    if cutout is not None:
        inputs.analysis = _try("cutout analysis", cutout_analysis, cutout, event, star)
    return inputs


# ---------------------------------------------------------------------------------------------- entry points
def single_transit_sheet(event, frame, output_path, star=None, score=None, online=True, cutout=None,
                         period_range=(1.0, 1000.0), limits=None, timeout=30, cache_dir=None, pixels=None):
    """Compute and write the vetting sheet of one single-transit event (PDF or PNG by extension).

    :param event: ``SingleTransitEvent`` (or a dict / Series row of a MORIARTY table)
    :param frame: light curve DataFrame (see the module docstring), all sectors of the star
    :param output_path: ``.pdf`` or ``.png`` path
    :param star: ``Star``; queried from the TIC when ``online`` and not given
    :param score: optional (time, score) arrays of the network
    :param online: query TESScut, SkyBoT, the TIC and ExoFOP (each optional, failures only lose their panel)
    :param cutout: optional pre-fetched cutout dict (time, flux, quality, wcs) instead of TESScut
    :param pixels: optional local target pixel files (paths or directories); TESScut only when none covers the event
    :return: the written path, or ``None`` if nothing could be written
    """
    try:
        inputs = prepare_sheet(event, frame, star=star, score=score, online=online, cutout=cutout,
                               period_range=period_range, timeout=timeout, cache_dir=cache_dir, pixels=pixels)
        return _atomic_save(draw_sheet(inputs, limits), output_path)
    except Exception as error:
        LOG.exception(f"single-transit sheet failed for {getattr(event, 'object_id', event)}: {error}")
        return None


def prepare_report(events, frames, stars=None, scores=None, online=True, period_range=(1.0, 1000.0), limits=None,
                   timeout=30, cache_dir=None, workers=4, pixels=None):
    """Everything a report needs, without drawing: ``[(event, inputs, chips)]`` from the most to the least worrying.

    A host report (SHERLOCK) calls this once and then takes ``cards_table(rows)`` for its tables and
    ``report_figures(rows)`` for its pages, around pages of its own. ``inputs`` is ``None`` for an event without a light
    curve or whose preparation failed; ``chips`` is then empty.

    :param events: list of ``SingleTransitEvent`` or rows of a MORIARTY events table
    :param frames: {object_id: light curve DataFrame} (one per star, all its sectors)
    :param stars: optional {object_id: Star}; scores: optional {(object_id, t0): (time, score)}
    :param workers: threads for the online queries (the drawing is sequential)
    :param pixels: optional {object_id: local target pixel files (paths or directories)}, e.g. SHERLOCK's ``tpfs/``;
        the pixel panels use them and query TESScut only for events no local file covers
    """
    from concurrent.futures import ThreadPoolExecutor
    events = [e if isinstance(e, SingleTransitEvent) else SingleTransitEvent.from_row(e) for e in events]
    stars = dict(stars or {})
    scores = scores or {}
    if online:
        _mast_timeout(timeout * 4)
        for object_id in {e.object_id for e in events}:
            if object_id not in stars or not _finite(stars[object_id].ra):
                stars[object_id] = _try("TIC star", query_star, object_id) or Star()
    neighbours = {}
    if online:
        for object_id, star in stars.items():
            if _finite(star.ra):
                neighbours[object_id] = _try("TIC neighbours", lambda s=star: _with_separation(query_neighbours(s), s))

    pixel_index = {object_id: _try("pixel files", pixel_files, paths) or []
                   for object_id, paths in (pixels or {}).items()}

    def prepare(event):
        frame = frames.get(event.object_id)
        if frame is None:
            return event, None
        try:
            return event, prepare_sheet(event, frame, star=stars.get(event.object_id), online=online,
                                        score=scores.get((event.object_id, event.t0)),
                                        neighbours=neighbours.get(event.object_id), period_range=period_range,
                                        timeout=timeout, cache_dir=cache_dir,
                                        pixels=pixel_index.get(event.object_id))
        except Exception as error:
            LOG.warning(f"single-transit report: {event.object_id} {event.t0:.3f} not prepared ({error})")
            return event, None

    with ThreadPoolExecutor(max(1, workers)) as pool:
        prepared = list(pool.map(prepare, events))
    rows = []
    for event, inputs in prepared:
        chips = _try("chips", chips_of, inputs, limits) if inputs is not None else None
        rows.append((event, inputs, chips or []))
    order = sorted(range(len(rows)), key=lambda k: (-_severity(rows[k][2]), rows[k][0].object_id, rows[k][0].t0))
    return [rows[k] for k in order]


COLOUR_NAMES = {BAD: "red", GOLD: "amber", OK: "green", BLUE: "blue", GREY: "grey"}


def verdict(chips):
    """'red' if a mandatory filter fails, 'amber' if only warnings, 'green' otherwise ('grey' without cards)."""
    colours = {c.color for c in chips}
    if not chips:
        return "grey"
    return "red" if BAD in colours else ("amber" if GOLD in colours else "green")


def cards_table(rows):
    """One row per event (in the order of ``rows``): the event columns, ``verdict`` and, per card, its colour, value
    and note (``<card>_colour``, ``<card>_value``, ``<card>_note``), for a CSV or a host table."""
    records = []
    for rank, (event, inputs, chips) in enumerate(rows, 1):
        record = {"rank": rank, **{k: getattr(event, k) for k in SingleTransitEvent.__dataclass_fields__},
                  "verdict": verdict(chips), "prepared": inputs is not None}
        for chip in chips:
            key = re.sub(r"[^a-z0-9]+", "_", chip.title.lower().replace("δ", "d")).strip("_")
            record[f"{key}_colour"] = COLOUR_NAMES.get(chip.color, chip.color)
            record[f"{key}_value"] = chip.value
            record[f"{key}_note"] = chip.note
        records.append(record)
    return pd.DataFrame(records)


def report_figures(rows, title=None, limits=None, header=True):
    """The pages of the report as matplotlib ``Figure``: the summary table of cards, then one sheet per event. A host
    saves them into its own ``PdfPages`` between pages of its own. Never raises for one event: a failed sheet is a
    short page that says why."""
    for fig in summary_pages(rows, title, header=header):
        yield fig
    for k, (event, inputs, _) in enumerate(rows, 1):
        note = f"event {k} of {len(rows)}"
        try:
            fig = draw_sheet(inputs, limits, page_note=note, header=header) if inputs is not None else \
                _stub_page(event, "no light curve for this star", note)
        except Exception as error:
            LOG.warning(f"single-transit report: sheet of {event.object_id} failed ({error})")
            fig = _stub_page(event, f"sheet not available: {error}", note)
        yield fig


CARD_COLOURS = {name: colour for colour, name in COLOUR_NAMES.items()}   # 'red' -> hex, for a host's own table


def figure_image(fig, output, dpi=200):
    """Save a figure (a sheet or a summary page, typically drawn with ``header=False``) as a PNG cropped to its
    content, for a host that places it in its own page (a reportlab ``Image``). ``output``: a path or a binary buffer."""
    fig.savefig(output, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    return output


def single_transit_report(events, frames, output_path, stars=None, scores=None, online=True, title=None,
                          period_range=(1.0, 1000.0), limits=None, timeout=30, cache_dir=None, workers=4,
                          cards_csv=None, pixels=None):
    """One PDF with the summary table of cards and a sheet per event (``prepare_report`` + ``report_figures``).

    :param cards_csv: optional path of the ``cards_table`` CSV
    :param pixels: optional {object_id: local target pixel files (paths or directories)} (see ``prepare_report``)
    :return: the written path, or ``None``. A sheet that fails becomes a short page; the report is still written.
    """
    try:
        rows = prepare_report(events, frames, stars=stars, scores=scores, online=online, period_range=period_range,
                              limits=limits, timeout=timeout, cache_dir=cache_dir, workers=workers, pixels=pixels)
        if cards_csv:
            _try("cards table", lambda: _atomic_write_text(os.path.abspath(cards_csv), cards_table(rows).to_csv(index=False)))
        directory = os.path.dirname(os.path.abspath(output_path))
        os.makedirs(directory, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=directory, suffix=".pdf")
        os.close(fd)
        try:
            with PdfPages(tmp) as pdf:
                for fig in report_figures(rows, title, limits):
                    pdf.savefig(fig)
            os.replace(tmp, output_path)
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
        return output_path
    except Exception as error:
        LOG.exception(f"single-transit report failed: {error}")
        return None


SEVERITY = {BAD: 3, GOLD: 1}
SUMMARY_ROWS = 26


def _severity(chips):
    return sum(SEVERITY.get(c.color, 0) for c in chips)


def summary_pages(rows, title=None, header=True):
    """Summary pages: one line per event (ordered from the most to the least worrying) with its warnings as cells."""
    pages = []
    names = [c.title for c in rows[0][2]] if rows and rows[0][2] else []
    for start in range(0, max(len(rows), 1), SUMMARY_ROWS):
        chunk = rows[start:start + SUMMARY_ROWS]
        with matplotlib.rc_context(report_style()):
            fig = Figure(figsize=PAGE_SIZE)
            if header:
                fig.text(.03, .962, title or "Single-transit candidates", fontsize=12.5, fontweight="bold", color=INK)
                fig.text(.97, .962, f"{len(rows)} events · summary {start // SUMMARY_ROWS + 1}", fontsize=8, color=MUTED,
                         ha="right")
                fig.add_artist(Line2D([.03, .97], [.93, .93], color=GRID, lw=.8))
            columns = [(.03, "#"), (.06, "star"), (.17, "t0 (BTJD)"), (.25, "dur. (h)"), (.31, "depth (ppt)"),
                       (.38, "S/N")]
            y0, step = .885, .031
            for x, label in columns:
                fig.text(x, y0 + .012, label, fontsize=6.5, color=MUTED, fontweight="bold")
            x_chips, w_chip = .43, .54 / max(len(names), 1)
            for j, name in enumerate(names):       # labels on two alternating lines so that neighbours never touch
                fig.text(x_chips + (j + .5) * w_chip, y0 + .010 + .012 * (j % 2), SHORT_TITLES.get(name, name),
                         fontsize=5.4, color=MUTED, ha="center", fontweight="bold")
            for r, (event, inputs, chips) in enumerate(chunk):
                y = y0 - (r + 1) * step
                values = [str(start + r + 1), event.object_id, f"{event.t0:.3f}", f"{event.duration_h:.2f}",
                          f"{event.depth_ppt:.2f}", f"{event.snr_red:.1f}" if _finite(event.snr_red) else "-"]
                for (x, _), value in zip(columns, values):
                    fig.text(x, y + .008, value, fontsize=6.5, color=INK)
                for j, chip in enumerate(chips):
                    fig.add_artist(FancyBboxPatch((x_chips + j * w_chip + .002, y + .002), w_chip - .004, step - .006,
                                                  boxstyle="round,pad=0,rounding_size=0.003",
                                                  transform=fig.transFigure, facecolor=chip.color, edgecolor="none"))
                    fig.text(x_chips + (j + .5) * w_chip, y + .009, _short(chip.short or chip.value, 11), fontsize=5,
                             color="white", ha="center")
                if inputs is None:
                    fig.text(x_chips, y + .008, "not prepared (no light curve)", fontsize=6, color=MUTED)
            fig.text(.03, .03, "Red: a mandatory filter of MORIARTY fails; amber: an optional check warns, or the network score is "
                     "below its calibrated threshold. Ordered by warnings (red counts 3, amber 1); one sheet per event "
                     "follows, in this order.", fontsize=6, color=MUTED)
        pages.append(fig)
    return pages


def _short(text, n=18):
    return text if len(text) <= n else text[:n - 1] + "…"


def _stub_page(event, text, note):
    with matplotlib.rc_context(report_style()):
        fig = Figure(figsize=PAGE_SIZE)
        fig.text(.03, .962, f"Single-transit vetting sheet · {event.object_id}", fontsize=12.5, fontweight="bold",
                 color=INK)
        fig.text(.97, .962, f"t0 {event.t0:.3f} BTJD · {note}", fontsize=8, color=MUTED, ha="right")
        fig.text(.5, .5, text, ha="center", va="center", color=MUTED, fontsize=9)
    return fig


def _try(name, function, *args):
    try:
        return function(*args)
    except Exception as error:
        LOG.warning(f"single-transit sheet: {name} unavailable ({error})")
        return None


def _mast_timeout(seconds):
    """Bound every MAST query (TIC, TESScut): astroquery waits 600 s by default."""
    try:
        from astroquery.mast import conf
        conf.timeout = int(seconds)
    except Exception:
        pass


def _with_separation(table, star):
    if table is None or table.empty or "ra" not in table.columns:
        return pd.DataFrame(columns=["name", "ra", "dec", "v", "sep_px"]) if table is not None and table.empty \
            else table
    cosd = np.cos(np.radians(star.dec))
    sep = np.hypot((table["ra"] - star.ra) * cosd, table["dec"] - star.dec) * 3600 / TESS_PIXEL_ARCSEC
    return table.assign(sep_px=sep)


def _tracks(star, objects, event, timeout):
    """Positions of the objects closer than 10 px at three times around the event."""
    close = objects.loc[objects["sep_px"] < 10]
    if close.empty:
        return None
    tracks = {name: {"ra": [], "dec": []} for name in close["name"]}
    d = event.duration_h / 24
    for dt in (-1.5 * d, -0.5 * d, 0.0, 0.5 * d, 1.5 * d):
        table = query_skybot(star, event.t0 + dt + BTJD_OFFSET, 0.08, timeout)
        for name in tracks:
            row = table.loc[table["name"] == name] if not table.empty else table
            if len(row):
                tracks[name]["ra"].append(row.iloc[0]["ra"])
                tracks[name]["dec"].append(row.iloc[0]["dec"])
                tracks[name].setdefault("dt", []).append(dt / d)
    out = {}
    for k, v in tracks.items():
        if len(v["ra"]) < 2:
            continue
        ra, dec, dt = np.array(v["ra"]), np.array(v["dec"]), np.array(v["dt"])
        fine = np.linspace(-0.5, 0.5, 41)       # during the transit, in units of its duration
        if dt.min() <= -0.5 and dt.max() >= 0.5:
            sep = _with_separation(pd.DataFrame({"ra": np.interp(fine, dt, ra), "dec": np.interp(fine, dt, dec)}),
                                   star)["sep_px"].min()
        else:
            sep = np.nan
        out[k] = {"ra": ra, "dec": dec, "min_sep_px": float(sep)}
    return out


def _sector_at(frame, t0):
    if "sector" not in frame.columns:
        return None
    near = frame.loc[np.abs(frame["time"] - t0) < 1, "sector"].dropna()
    return int(near.iloc[0]) if len(near) else None


def _atomic_save(fig, output_path):
    directory = os.path.dirname(os.path.abspath(output_path))
    os.makedirs(directory, exist_ok=True)
    suffix = os.path.splitext(output_path)[1].lower() or ".pdf"
    fd, tmp = tempfile.mkstemp(dir=directory, suffix=suffix)
    os.close(fd)
    try:
        if suffix == ".pdf":
            with PdfPages(tmp) as pdf:
                pdf.savefig(fig)
        else:
            fig.savefig(tmp, dpi=130)
        os.replace(tmp, output_path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return output_path
