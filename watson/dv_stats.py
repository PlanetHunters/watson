# Copyright (c) 2017 United States Government as represented by the Administrator of the National Aeronautics and Space
# Administration. All Rights Reserved. NASA acknowledges the SETI Institute's primary role in authoring and producing the Kepler
# Data Processing Pipeline under Cooperative Agreement Nos. NNA04CC63A, NNX07AD96A, NNX07AD98A, NNX11AI13A, NNX11AI14A, NNX13AD01A
# & NNX13AD16A.
#
# This file is a Modification, derived from the Kepler Data Processing Pipeline of the NASA Ames Research Center
# (https://github.com/nasa/kepler-pipeline), and is distributed under the NASA Open Source Agreement 1.3, not under the MIT license
# of the rest of WATSON: see resources/NASA-OPEN-SOURCE-AGREEMENT-1.3.txt. NASA does not endorse it.
#
# Originator of the Modification: the authors of WATSON (PlanetHunters). Alterations, 2026-12-30: algorithms rewritten from MATLAB to
# Python; own autoregressive fill of the gaps; saddlepoint approximation instead of the convolution in the bootstrap; size of the
# planet from the depth instead of a transit fit; segments and cadence from the times, with settings for K2 and TESS.
"""
The three scalars of WATSON-NET that come from the Data Validation (DV) of the Kepler pipeline, measured on a light curve of
Kepler, K2 or TESS: the bootstrap false alarm probability, the albedo statistic and the planet effective temperature statistic.
WATSON-NET was trained with the values of Kepler DR25; the SPOC pipeline of TESS computes the same quantities.

``dv_statistics`` is the entry point. Written after the public source of the pipeline (github.com/nasa/kepler-pipeline):
  compute_statistics_time_series.m, set_whitening_coefficients.m, moving_circular_mad.m    single event statistics (SES)
  compute_weak_secondary_diagnostics (fold_statistics_and_apply_vetoes.m), compute_robust_statistic.m   weak secondary
  generate_histogram_by_convolution.m, estimate_mes_distribution_by_2d_convolution.m, fit_bootstrap_cdf.m   bootstrap
  identify_and_remove_phase_shifting_harmonics.m, detrend_edges_of_time_series.m   preparation of each segment
  perform_dv_secondary_modeling.m   albedo and temperature
with the parameters of the DR25 runs (parameters/tps_dv/Q01-to-Q17_*). The autoregressive fill of the gaps and of the removed
transits follows the idea of the pipeline and is not a line by line port. The fill is a random draw: the values change a little
with the seed, so ``dv_statistics`` averages several.

The cadence and the segments come from the times, so a new sector needs no change here.

Spearman correlation with the official values, with the size and star of the catalogue, on signals not used to write it:
  350 KOIs against DR25            0.95 MES, 0.62 temperature, 0.70 albedo
  74 TOIs against the SPOC reports 0.30 temperature, 0.42 albedo (median distances of 1.5 and 0.6; 3.0 and 1.4 with the simpler
                                   methods of WATSON, whose correlations are 0.34 and 0.44)
Weak detections whose DR25 false alarm probability is above 1e-7 are not reproduced. K2 was not compared.
"""
import logging
import os
from collections import namedtuple
from multiprocessing import Pool

import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_solve_banded, cholesky_banded, solve_banded
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
from scipy.special import log_ndtr, ndtr, ndtri

HERE = os.path.dirname(os.path.abspath(__file__))
LONG_CADENCE = 0.0204336008                  # d, Kepler long cadence: shorter cadences are binned to the multiple closest to it
SEGMENT_GAP, SEGMENT_MIN = 0.6, 200          # d without data that ends a segment; points that a segment needs
FILL_MIN = 100                               # good points left that a segment needs to be filled and to count
BIN_MIN = 0.5                                # fraction of the points of a bin that it needs
PULSES = np.array([1, 1.5, 2, 2.5, 3, 3.5, 4.5, 5, 6, 7.5, 9, 10.5, 12.5, 15])     # h, trial durations of the TESS pipeline
KEPLER_PULSES = np.array([1.5, 3, 6, 12, 15])     # h, the only ones present in the DR25 table
# BKJD between the quarters of Kepler, a mission that will have no more. Cutting at the gaps also cuts at the monthly pauses, and the
# temperature statistic of 350 KOIs correlated less with DR25 (0.57 against 0.62)
KEPLER_QUARTERS = np.array([130.88, 167.25, 259.34, 350.94, 442.85, 538.8, 629.73, 727.46, 805.43,
                            906.38, 1000.74, 1098.87, 1182.38, 1273.6, 1372.4, 1471.62, 1558.59])
VAR_WINDOW, SUPER, RHO, PEAK_RANGE, HAIRCUT = 7, 3, 0.95, 2.0, 12.0
BIN, MAX_BINS, RESOLUTION, SEARCH = 0.1, 4096, 256, 7.1
GAP_LONG, GAP_PAD = 20, 12                     # cadences
ZERO_DAYS, ZERO_DENSITY, N_PEAKS, PEAK_MAX, PEAK_FLOOR = 2.0, 4.0, 3, 7.1, 2.0


def daubechies(n=12):
    """Minimum-phase low-pass scaling filter of length n (sum sqrt 2)."""
    from math import comb
    k = n // 2
    p = np.array([comb(k - 1 + i, i) for i in range(k)], float)       # P(y), y = (2 - z - 1/z)/4
    poly = np.zeros(1)
    for c in p[::-1]:                                                 # Horner in y, multiplied by z at each order
        poly = np.convolve(poly, [-.25, .5, -.25]); poly[len(poly) // 2] += c
    r = np.roots(poly); r = r[np.abs(r) < 1]
    h = np.real(np.poly(np.r_[r, -np.ones(k)]))
    return h / h.sum() * np.sqrt(2)


H0 = daubechies()


def banks(n):
    nb = int(np.log2(n)) - int(np.floor(np.log2(len(H0)))) + 1
    h1 = H0[::-1] * (-1.) ** np.arange(len(H0))
    HL, HH = np.fft.fft(H0, n), np.fft.fft(h1, n)
    GL, GH = np.fft.fft(H0[::-1], n), np.fft.fft(h1[::-1], n)
    H, G = np.zeros((nb, n), complex), np.zeros((nb, n), complex); hp = np.ones(n, complex); gp = hp.copy()
    for i in range(nb):
        if i == nb - 1: HH = GH = np.ones(n)
        H[i], G[i] = HH * hp, GH * gp
        hp = hp * HL; gp = gp * GL
        HL, GL, HH, GH = (np.tile(a[::2], 2) for a in (HL, GL, HH, GH))
    return H, G


_banks = {}
def get_banks(n):
    if n not in _banks: _banks[n] = banks(n)
    return _banks[n]


def shift_of(i, nb): f = min(i + 1, nb - 1); return (len(H0) - 1) * 2 ** (f - 1)


def owt(x):
    n = len(x); H, _ = get_banks(n); nb = len(H)
    w = np.real(np.fft.ifft(np.fft.fft(x)[None] * H, axis=1))
    return np.array([np.roll(w[i], -shift_of(i, nb)) for i in range(nb)])


def iowt(w):
    nb, n = w.shape; _, G = get_banks(n); out = np.zeros(n)
    for i in range(nb):
        y = np.real(np.fft.ifft(np.fft.fft(np.roll(w[i], -shift_of(i, nb))) * G[i]))
        out += np.roll(y, len(H0) - 1) * 2. ** -min(i + 1, nb - 1)
    return out


def whitening_coefficients(w, window):
    nb, n = w.shape; c = np.empty_like(w)
    for i in range(nb):
        size = window * 2 ** i
        if size < n:
            if size > 400:                                            # decimated for speed: the MAD hardly changes over size/50
                k = max(1, size // 200); pad = np.r_[w[i, -size:], w[i], w[i, :size]]
                m = np.full(len(pad) // k, np.nan); trim = pad[:len(m) * k].reshape(-1, k)
                med = 0.
                a = np.abs(trim - med); q = 200
                cs = np.arange(0, len(m)); half = size // (2 * k)
                pos = np.arange(size // k, (size + n) // k + 1)
                val = np.array([np.median(a[max(0, p - half):p + half + 1]) for p in pos])
                mad = np.interp(np.arange(n) + size, (pos + .5) * k, val)
            else: mad = median_filter(np.abs(w[i]), size=size, mode='wrap')
        else:
            med = np.median(w[i]) if i == nb - 1 else 0.
            mad = np.full(n, np.median(np.abs(w[i] - med)))
        c[i] = (np.maximum(mad, max(.25 * np.median(mad), 1e-12)) / 0.6745) ** -2
    return c


def reflect(x, n):
    """Extend a quarter to n points: reflections of both ends joined by a sigmoid, continuous when wrapped around."""
    m = n - len(x)
    if m <= 0: return x.copy()
    k = int(np.ceil(m / len(x))); left, right, f = [], [], x[::-1]
    for _ in range(k): left.append(f); right.insert(0, f); f = f[::-1]
    left, right = np.concatenate(left)[:m], np.concatenate(right)[-m:]
    u = 1 / (1 + np.exp(-(np.arange(m) - (m - 1) / 2) / max(.02 * m, .5)))
    return np.r_[x, left * (1 - u) + right * u]


def detrend_edges(y, gap):
    """Subtract a robust fit of exponentials at both ends of the quarter plus a line (exponential_edge_detrending)."""
    i = np.flatnonzero(~gap); n = len(y); r = np.ptp(np.percentile(y[i], [.5, 99.5])) or 1.; v = y[i] / r; i = i[::4]; v = v[::4]
    f = lambda p, x: p[0] * np.exp(-x / p[1]) + p[2] + p[3] * x / n + p[4] * np.exp(-(n - 1 - x) / p[5])
    sc = max(1.4826 * np.median(np.abs(np.diff(v))), 1e-3)
    try: p = least_squares(lambda p: f(p, i) - v, [v[0], 49, 0, 0, v[-1], 49], loss='soft_l1', f_scale=2 * sc, bounds=([-50, 3, -50, -50, -50, 3], [50, 500, 50, 50, 50, 500]), max_nfev=40).x
    except Exception: return y
    return y - r * f(p, np.arange(n))


def giant_transits(y, gap):
    """Deep dips or rises (identify_giant_transits): more than 10 times the MAD of the residuals of the opposite side."""
    x = np.interp(np.arange(len(y)), np.flatnonzero(~gap), y[~gap]); out = np.zeros(len(y), bool)
    for v in (x, -x):
        size = 147
        while True:
            m = np.zeros(len(y), bool)
            for _ in range(2):                                         # the second pass estimates the trend without the first dips
                u = np.interp(np.arange(len(y)), np.flatnonzero(~m), v[~m]); r = v - median_filter(u, size, mode='nearest'); r = r - np.median(r[~m])
                up = r[(r > 0) & ~m]; m = r < -10 * np.median(np.abs(up - np.median(up))); k = np.convolve(m, np.ones(3), 'same')
                m = m | (np.convolve(m & (k > 1), np.ones(5), 'same') > 0)
                if m.mean() > .9: break
            if m.mean() <= .2 or size < 54: break
            size = size // 2 // 2 * 2 + 1
        out |= m
    return out


def remove_harmonics(y, gap):
    """Remove the oscillations of one quarter (identify_and_remove_phase_shifting_harmonics): peaks of the periodogram above the
    smoothed background, at most 25, with their frequencies refined by least squares."""
    n = len(y); sc = n / 4778; odd = lambda v: int(round(v * sc)) // 2 * 2 + 1
    nmax, sep, win = int(round(25 * sc)), int(round(25 * sc)), max(odd(47), 5)
    big = giant_transits(y, gap)
    use = ~gap & ~big
    if big.mean() > .5 or use.sum() < .3 * n: return y
    t = np.arange(n, dtype=float); u = np.flatnonzero(use); base = np.interp(t, u, y[use]); x = base; nf = 2 ** int(np.ceil(np.log2(n))); half = nf // 2
    # chi2 with 2 degrees of freedom: quantile = -2 ln(1 - p)
    thr = -2 * np.log(-np.expm1(np.log1p(-.001) / half)); hann = .5 - .5 * np.cos(2 * np.pi * np.arange(n) / (n - 1)); found, seen = np.array([]), set(); coef = None
    while len(found) < nmax:
        P = np.abs(np.fft.rfft(x * hann, nf)[:half]) ** 2; pad = win // 2
        q = np.r_[np.full(pad, np.median(P[:win])), P, np.full(pad, np.median(P[-win:]))]; q = median_filter(q, win)[pad:pad + half] / (2 * np.log(2))
        q = np.r_[np.full(pad, np.median(q[:win])), q, np.full(pad, np.median(q[-win:]))]; bg = np.convolve(q, np.ones(win) / win, 'valid'); w = P / bg
        new = []
        for k in np.argsort(-w):
            if w[k] <= thr or len(new) >= nmax - len(found): break
            if k in seen or any(abs(k - j) < sep for j in new): continue
            new.append(int(k))
        if not new: break
        seen.update(new); fr = np.unique(np.r_[found, np.array(new) / nf]); tu, yu = t[u], base[u]
        for _ in range(10):
            ph = 2 * np.pi * np.outer(tu, fr); C, S = np.cos(ph), np.sin(ph); A = np.c_[C, S]; c = _solve(A, yu); a, b = c[:len(fr)], c[len(fr):]
            D = 2 * np.pi * tu[:, None] * (b * C - a * S); d = _solve(np.c_[A, D], yu)[2 * len(fr):]; d = np.clip(d, -.5 / nf, .5 / nf); fr = fr + d
            if np.abs(d).max() < 1e-3 / nf: break
        fr = np.unique(np.abs(fr)); ph = 2 * np.pi * np.outer(tu, fr); coef = _solve(np.c_[np.cos(ph), np.sin(ph)], yu); found = fr
        ph = 2 * np.pi * np.outer(t, fr); H = np.c_[np.cos(ph), np.sin(ph)] @ coef; z = base - H; x = np.interp(t, u, z[use])
    return y if coef is None else y - H


def _solve(A, y):
    s = np.sqrt((A ** 2).sum(0)) + 1e-300; B = A / s; G = B.T @ B; G[np.diag_indices_from(G)] += 1e-9
    return np.linalg.solve(G, B.T @ y) / s


def fill(y, bad, rng, order=25):
    """Replace the bad points by a random draw from an autoregressive model of the series conditioned on all the good points."""
    good = np.flatnonzero(~bad); n = len(y); miss = np.flatnonzero(bad)
    if len(good) < FILL_MIN: return np.zeros_like(y)
    order = min(order, len(good) // 8)
    if not len(miss): return y.copy()
    x = np.interp(np.arange(n), good, y[good]); c = np.median(y[good]); x = x - c
    L = np.lib.stride_tricks.sliding_window_view(x, order + 1); ok = np.lib.stride_tricks.sliding_window_view(~bad, order + 1).mean(1) == 1
    if ok.sum() < 10 * order: ok = np.lib.stride_tricks.sliding_window_view(~bad, order + 1)[:, -1] & (np.lib.stride_tricks.sliding_window_view(~bad, order + 1).mean(1) > .5)
    A, t = L[ok][:, :-1][:, ::-1], L[ok][:, -1]; w = np.ones(len(t)); d = np.median(np.abs(np.diff(x[good]))) ** 2 * 1e-3
    for _ in range(4):
        G = (A * w[:, None]).T @ A; phi = np.linalg.solve(G + np.eye(order) * (d * len(t) + 1e-30), (A * w[:, None]).T @ t); r = t - A @ phi; s = 1.4826 * np.median(np.abs(r)) + 1e-30; w = 1 / np.maximum(1, (np.abs(r) / (2.5 * s))) ** 2
    e = np.r_[1., -phi]; q = np.correlate(e, e, 'full')[order:]                     # precision matrix of the series (Toeplitz, banded)
    q[0] += 1e-6 * q[0]; z = np.where(bad, 0., x); k = np.convolve(z, np.r_[q[::-1], q[1:]], 'same')[miss]
    nb = min(order, len(miss) - 1); B = np.zeros((nb + 1, len(miss)))                                              # upper banded form of its block of missing points
    for j in range(nb + 1):
        dd = miss[j:] - miss[:len(miss) - j] if j else np.zeros(len(miss), int); B[nb - j, j:] = np.where(dd <= order, q[np.minimum(dd, order)], 0)
    try: U = cholesky_banded(B); v = cho_solve_banded((U, False), -k) + solve_banded((0, nb), U, rng.normal(size=len(miss)) * s)
    except (ValueError, np.linalg.LinAlgError): v = np.full(len(miss), np.nan)
    if not np.isfinite(v).all(): v = x[miss] + rng.normal(size=len(miss)) * s
    lo, hi = x[good].min(), x[good].max(); out = y.copy(); out[miss] = np.clip(v, lo, hi) + c
    return out


class Curve:
    """Light curve on a regular grid of about 30 minutes, in segments (sectors, quarters or orbits) that are treated apart: the star
    falls on another detector or the trends start again. The cadence and the segments come from the times, not from a calendar."""
    def __init__(self, time, flux, seed=0, boundaries=None):
        self.rng = np.random.default_rng(seed)
        time, flux = np.asarray(time, float), np.asarray(flux, float); ok = np.isfinite(time) & np.isfinite(flux) & (flux != 0)
        time, k = np.unique(time[ok], return_index=True); flux = flux[ok][k]
        if len(time) < SEGMENT_MIN: raise ValueError(f"Only {len(time)} valid points")
        native = np.median(np.diff(time)); index = np.r_[0, np.cumsum(np.maximum(np.round(np.diff(time) / native), 1))]
        native = np.polyfit(index, time, 1)[0]                        # the median of the differences has the motion of the spacecraft
        per_bin = max(int(round(LONG_CADENCE / native)), 1); self.cadence = native * per_bin
        self.t0 = time[0] + (per_bin - 1) / 2 * native; n = np.maximum(np.round((time - self.t0) / self.cadence).astype(int), 0)
        size = n[-1] + 1; count = np.bincount(n, minlength=size); total = np.bincount(n, flux, minlength=size)
        self.gap = count < max(per_bin * BIN_MIN, 1); self.y = np.zeros(size); self.quarters = []
        good = np.flatnonzero(~self.gap)
        if boundaries is None: cut = np.flatnonzero(np.diff(good) * self.cadence > SEGMENT_GAP) + 1
        else: cut = np.searchsorted(self.t0 + good * self.cadence, boundaries)
        for part in np.split(good, cut):
            f = total[part] / count[part]; med = np.median(f) if len(part) >= SEGMENT_MIN else 0
            if not med > 0: self.gap[part] = True; continue
            self.y[part] = f / med - 1; self.quarters.append(slice(part[0], part[-1] + 1))
        if not self.quarters: raise ValueError("No segment with enough points")
        self.weight = ~self.gap
        for q in self.quarters:                                       # no weight next to quarter edges and long gaps
            g = np.r_[True, self.gap[q], True].astype(int); d = np.diff(g); a, b = np.flatnonzero(d == 1), np.flatnonzero(d == -1)     # gap starts, ends
            for e in a:
                nxt = b[b > e]; long = not len(nxt) or nxt[0] - e >= GAP_LONG
                if long: self.weight[max(q.start + e - GAP_PAD, q.start):q.start + e] = False
            for e in b:
                prv = a[a < e]; long = not len(prv) or e - prv[-1] >= GAP_LONG
                if long: self.weight[q.start + e:q.start + e + GAP_PAD] = False
        self.x = np.zeros_like(self.y)
        for q in self.quarters: self.x[q] = fill(remove_harmonics(detrend_edges(self.y[q], self.gap[q]), self.gap[q]), self.gap[q], self.rng)
        self.size = 2 ** int(np.ceil(np.log2(max((q.stop - q.start for q in self.quarters), default=4096))))

    def remove(self, mask):
        """Fill and give zero weight to the cadences of mask (transits of other signals, positive outliers)."""
        mask = mask & ~self.gap
        for q in self.quarters:
            if mask[q].any(): self.x[q] = fill(self.x[q], mask[q], self.rng)
            if (~(mask | self.gap)[q]).sum() < FILL_MIN: self.weight[q] = False
        self.weight = self.weight & ~mask

    def haircut(self, width=3, loops=5):
        """Remove the positive outliers of the whitened flux."""
        for _ in range(loops):
            m = (Statistics(self, width).whitened() > HAIRCUT) & self.weight
            if not m.any(): break
            self.remove(m)
        return self

    def times(self):
        return self.t0 + np.arange(len(self.x)) * self.cadence

    def copy(self):
        c = object.__new__(Curve); c.__dict__.update(self.__dict__); c.x, c.weight = self.x.copy(), self.weight.copy(); return c


def in_transit(curve, period, epoch, half_width):
    """Cadences of the grid closer than half_width (d) to a transit."""
    return np.abs((curve.times() - epoch + period / 2) % period - period / 2) < half_width


def trial_width(duration, cadence, pulses=PULSES):
    """Trial pulse (cadences) closest to a transit duration (h), when the one of the detection is not known."""
    return int(round(pulses[np.argmin(np.abs(np.log(pulses / duration)))] / (cadence * 24)))


def pulse(width):
    """Mean transit shape of the pipeline sampled at the three sub-cadence phases, depth 1."""
    m = np.loadtxt(f"{HERE}/resources/kepler_master_pulse.txt"); L = len(m)
    b = CubicSpline(np.arange(1, L + 1), m)((L - 1) / (2 * width) + 1 + np.arange(width) * (L - 1) / width); b = b / np.abs(b.min())
    p = np.zeros((width + 1, 3)); p[:width, 0] = p[:width, 1] = b; p[1:, 2] = b; p[-1, 1] = p[-2, 1]; p[0, 2] = p[1, 2]
    p[0] *= [1, 2 / 3, 1 / 3]; p[-1] *= [0, 1 / 3, 2 / 3]
    return p


class Statistics:
    """Whitened matched filter of a curve for one trial duration (cadences)."""
    def __init__(self, curve, width, noise=None):
        noise = noise or curve                                        # curve without the transits, for the noise
        self.c, self.width, self.pulse = curve, width, pulse(width); n = len(curve.x)
        self.corr, self.norm = np.zeros((n, SUPER)), np.zeros((n, SUPER)); self.coef = []
        N = curve.size; S = []
        for j in range(SUPER):
            s = np.zeros(N); s[:width + 1] = self.pulse[:, j]; s = owt(s); S.append((np.conj(np.fft.fft(s[:-1], axis=1)), np.conj(np.fft.fft(s[:-1] ** 2, axis=1))))
        f = 2. ** -np.arange(1, len(s)); sh = width // 2
        for q in curve.quarters:
            L = q.stop - q.start; x = curve.x[q] - np.median(curve.x[q]); w = owt(reflect(x, N)); v = w if noise is curve else owt(reflect(noise.x[q] - np.median(noise.x[q]), N)); k = whitening_coefficients(v, VAR_WINDOW * width); self.coef.append((w, k))
            A, B = np.fft.fft((w * k)[:-1], axis=1), np.fft.fft(k[:-1], axis=1)
            for j in range(SUPER):
                self.corr[q, j] = np.roll(np.real(np.fft.ifft(f @ (S[j][0] * A))), sh)[:L]
                self.norm[q, j] = np.sqrt(np.maximum(np.roll(np.real(np.fft.ifft(f @ (S[j][1] * B))), sh)[:L], 0))

    def whitened(self, model=None):
        """Whitened flux (model None) or whitened model, on the grid."""
        out = np.zeros(len(self.c.x))
        for q, (w, k) in zip(self.c.quarters, self.coef):
            if model is not None:
                if not model[q].any(): continue
                z = np.zeros(self.c.size); z[:q.stop - q.start] = model[q]; w = owt(z)
            out[q] = iowt(w * np.sqrt(k))[:q.stop - q.start]
        return out


@njit(cache=True)
def _fold(corr, norm2, period, step, min_ses):
    n = len(corr); m = int(np.ceil(period / step)); mes = np.zeros(m); lag = np.zeros(m)
    for i in range(m):
        p = i * step; lag[i] = p; c = s = 0.; k = 0
        while True:
            j = int(np.floor(p + .5))
            if j >= n: break
            if norm2[j] > 0: c += corr[j]; s += norm2[j]; k += 1
            p += period
        if k >= min_ses and s > 0: mes[i] = c / np.sqrt(s)
    return mes, lag


def robustfit(x, y):
    """MATLAB robustfit (bisquare 4.685, no constant): coefficient, uncertainty, weights."""
    b = (x @ y) / (x @ x); h = np.minimum(x * x / (x @ x), .9999); adj = 1 / np.sqrt(1 - h)
    s0 = np.sqrt(np.sum((y - b * x) ** 2) / max(len(x) - 1, 1)); tiny = 1e-6 * (np.std(y) or 1); w = np.ones(len(x))
    for _ in range(50):
        r = (y - b * x) * adj; s = max(np.median(np.sort(np.abs(r))[0:]) / .6745, tiny); u = r / (s * 4.685)
        w = np.where(np.abs(u) < 1, (1 - u * u) ** 2, 0.); d = (w * x * x).sum()
        if d <= 0: break
        n = (w * x * y).sum() / d
        if abs(n - b) < 1e-8 * max(abs(n), abs(b)): b = n; break
        b = n
    r = (y - b * x) * adj; s = max(np.median(np.abs(r)) / .6745, tiny); u = r / (s * 4.685); m = len(x)
    psi, dpsi = u * np.where(np.abs(u) < 1, (1 - u * u) ** 2, 0), np.where(np.abs(u) < 1, (1 - u * u) * (1 - 5 * u * u), 0)
    m1 = dpsi.mean(); m2 = (((1 - h) * psi ** 2).sum()) / max(m - 1, 1)
    K = 1 + (1 / m) * (1 - m1) / m1 if m1 > 0 else 1
    rs = K * np.sqrt(m2) * s * 4.685 / m1 if m1 > 0 else s
    sig = max(rs, np.sqrt((s0 ** 2 * 1 + rs ** 2 * m) / (1 + m)))
    return b, sig / np.sqrt(x @ x), w


def weak_secondary(curve, period, epoch, width, min_events=3):
    """Depth (ppm), uncertainty, MES and phase (d) of the strongest dip away from the transit."""
    P = period / curve.cadence; pad = max(min(np.ceil(width * PEAK_RANGE), np.ceil(.5 * (.5 * P - width))), 0)
    c = curve.copy(); mask = in_transit(curve, period, epoch, (width / 2 + pad) * curve.cadence); c.remove(mask); st = Statistics(c, width)
    w = np.repeat(c.weight & ~mask, SUPER); C, N2 = st.corr.ravel() * w, st.norm.ravel() ** 2 * w
    step = min((1 - RHO) * width * SUPER, 1.); mes, lag = _fold(C, N2, P * SUPER, step, min_events)
    ok = lag <= len(C) - (min_events - 1) * P * SUPER - 1; mes, lag = mes[ok], lag[ok]
    if not (mes != 0).any(): return dict(depth=0., err=-1., mes=0., phase=np.nan, mad=-1.)
    k = _peak(mes); z = mes[mes != 0]; idx = np.floor(lag[k] + np.arange(int(len(C) / (P * SUPER)) + 1) * P * SUPER + .5).astype(int); idx = idx[idx < len(C)]; idx = idx[N2[idx] > 0]
    model = np.zeros(len(c.x)); sh = width // 2
    for i in idx:
        p = st.pulse[:, i % SUPER]; a = i // SUPER - sh; j = np.arange(len(p)) + a; g = (j >= 0) & (j < len(model)) & (p != 0); model[j[g]] = p[g]
    x, y = st.whitened(model), st.whitened(); m = (model != 0) & (c.weight & ~mask)
    out = dict(depth=0., err=-1., mes=mes[k], mad=np.median(np.abs(z - np.median(z))), median=np.median(z))
    if m.sum() > 3:
        d, e, _ = robustfit(x[m], y[m]); out.update(depth=d * 1e6, err=e * 1e6)
    t = lag[k] / SUPER * curve.cadence + curve.t0; out['phase'] = (t - epoch + period / 2) % period - period / 2
    return out


def _peak(m):
    """Centre of the highest peak (cubic fit within half maximum, at most 10 points each side)."""
    k = int(np.argmax(m)); a = b = k
    while a > 0 and k - a < 10 and m[a - 1] > m[k] / 2: a -= 1
    while b < len(m) - 1 and b - k < 10 and m[b + 1] > m[k] / 2: b += 1
    if b - a < 4 or k in (0, len(m) - 1): return k
    i = np.arange(a, b + 1); f = np.polyval(np.polyfit(i - k, m[i], 3), i - k); return int(i[np.argmax(f)])


def transit_mes(curve, period, epoch, width):
    """Multiple event statistic at the ephemeris (best phase within half a duration)."""
    clean = curve.copy(); clean.remove(in_transit(curve, period, epoch, (width / 2 + min(np.ceil(width * .5), 4)) * curve.cadence))
    st = Statistics(curve, width, clean); w = np.repeat(curve.weight, SUPER); C, N2 = st.corr.ravel() * w, st.norm.ravel() ** 2 * w
    mes, lag = _fold(C, N2, period / curve.cadence * SUPER, 1., 1); t = lag / SUPER * curve.cadence + curve.t0
    near = np.abs((t - epoch + period / 2) % period - period / 2) < width * curve.cadence / 2
    return mes[near].max() if near.any() else np.nan


def transit_depth(curve, period, epoch, width):
    """Depth (ppm) and uncertainty of the transit itself, with the same robust fit as the weak secondary."""
    clean = curve.copy(); clean.remove(in_transit(curve, period, epoch, (width / 2 + min(np.ceil(width * .5), 4)) * curve.cadence)); st = Statistics(curve, width, clean)
    n = len(curve.x); i0 = (epoch - curve.t0) / curve.cadence * SUPER; P = period / curve.cadence * SUPER; model = np.zeros(n)
    for i in np.round(i0 + np.arange(np.ceil(-i0 / P), np.floor((n * SUPER - 1 - i0) / P) + 1) * P).astype(int):
        p = st.pulse[:, i % SUPER]; j = np.arange(len(p)) + i // SUPER - width // 2; g = (j >= 0) & (j < n) & (p != 0); model[j[g]] = p[g]
    m = (model != 0) & curve.weight
    return robustfit(st.whitened(model)[m], st.whitened()[m])[:2] if m.sum() > 3 else (np.nan, np.nan)


# ---------------------------------------------------------------- bootstrap
def bootstrap_tail(corr, norm, n_transits):
    """log10 P(MES > x) on a grid of x, from the joint cumulant generating function of (C, N^2) (Lugannani-Rice)."""
    s = np.median(np.abs(corr - np.median(corr))) or 1.; c, q = corr / s, (norm / s) ** 2; q0 = q.mean(); q = q / q0; c = c / np.sqrt(q0)
    if len(c) > 20000: k = np.linspace(0, len(c) - 1, 20000).astype(int); o = np.argsort(c); c, q = c[o][k], q[o][k]
    n = n_transits; xs = np.arange(2., 14., .1); lp = np.full(len(xs), np.nan); t = 0.05
    # event sum(C) > x sqrt(sum(q)); linearised about the tilted mean of sum(q), iterated: a = x/(2 sqrt(Q)) is the slope
    for i, x in enumerate(xs):
        Q = float(n); ok = False
        for _ in range(60):
            a = x / (2 * np.sqrt(Q)); z = c - a * q; target = a * Q / n                      # mean of z needed per transit
            lo, hi = 0., max(t * 2, .1)
            def mom(t):
                e = t * z; m = e.max(); w = np.exp(e - m); W = w.sum(); mu = (w * z).sum() / W; return m + np.log(W / len(z)), mu, (w * (z - mu) ** 2).sum() / W, w / W
            if z.max() <= target: break
            while mom(hi)[1] < target and hi < 1e4: hi *= 2
            for _ in range(60):
                t = (lo + hi) / 2
                if mom(t)[1] < target: lo = t
                else: hi = t
                if hi - lo < 1e-9 * hi: break
            K, mu, var, w = mom(t); Qn = n * (w * q).sum()
            if abs(Qn - Q) < 1e-6 * Q: ok = True; break
            Q = Qn
        if not ok: continue
        d = 2 * n * (t * target - K)
        if d <= 0 or var <= 0: continue
        r, uu = np.sqrt(d), t * np.sqrt(n * var); lr = log_ndtr(-r); phi = -r * r / 2 - .5 * np.log(2 * np.pi)
        v = np.exp(phi - lr) * (1 / uu - 1 / r)
        if 1 + v > 0: lp[i] = (lr + np.log1p(v)) / np.log(10)
    return xs, lp


def bootstrap_model(curve, period, epoch, width, n_transits=None):
    """Gaussian (mean, std) equivalent to the bootstrap distribution, and a function that gives the FAP of a MES."""
    pad = min(np.ceil(width * .5), 4); c = curve.copy(); mask = in_transit(curve, period, epoch, (width / 2 + pad) * curve.cadence); c.remove(mask); st = Statistics(c, width)
    C, N = st.corr[:, 0], st.norm[:, 0]; w = c.weight & ~mask & (N > 0); ses = np.where(w, C / np.where(N > 0, N, 1), 0.)
    v = w.copy()
    for sign in (1, -1):
        for _ in range(N_PEAKS):
            z = sign * ses * v; i = int(np.argmax(z))
            if z[i] <= PEAK_MAX: break
            a = b = i
            while b < len(z) - 2 and (sign * ses[b] >= PEAK_FLOOR or sign * ses[b + 1] >= PEAK_FLOOR): b += 1
            while a > 1 and (sign * ses[a] >= PEAK_FLOOR or sign * ses[a - 1] >= PEAK_FLOOR): a -= 1
            v[a:b + 1] = False
    sg = np.sign(ses); ch = (sg * np.roll(sg, 1) < 0).astype(float); k = int(round(ZERO_DAYS / curve.cadence)) + 1; cnt = np.convolve(ch, np.ones(k), 'same')
    dense = cnt > np.median(cnt[w]) / ZERO_DENSITY
    v = v & dense if (v & dense).any() else w
    if n_transits is None:
        e = np.arange(np.ceil((curve.t0 - epoch) / period), np.floor((curve.times()[-1] - epoch) / period) + 1)
        i = np.clip(np.round((epoch + e * period - curve.t0) / curve.cadence).astype(int), 0, len(curve.weight) - 1); n_transits = int(curve.weight[i].sum())
    if v.sum() < 500 or n_transits < 1: return np.nan, np.nan, n_transits, None
    x, lp = bootstrap_tail(C[v], N[v], n_transits); f = np.isfinite(lp) & (lp < -4) & (lp > -13)
    if f.sum() < 3: return np.nan, np.nan, n_transits, None
    z = -ndtri(10 ** lp[f]); sd, mu = np.polyfit(z, x[f], 1)
    r = least_squares(lambda p: log_ndtr(-(x[f] - p[0]) / p[1]) / np.log(10) - lp[f], [mu, sd], loss='soft_l1', f_scale=.05, bounds=([-np.inf, 1e-3], np.inf)); mu, sd = r.x
    good = np.isfinite(lp); xi, li = x[good], lp[good]; top = xi[li >= -13.5].max()
    def fap(mes): return 10 ** np.interp(mes, xi, li) if mes <= top else float(ndtr(-(mes - mu) / sd))
    return mu, sd, n_transits, fap


# ---------------------------------------------------------------- secondary modelling
R_EARTH_AU = 6378.137e3 / 1.495978707e11
def secondary_statistics(depth, err, ror, ror_err, sma, sma_err, rp, rp_err, teff, teff_err, teq, teq_err):
    """Albedo and temperature statistics from the depth (ppm) of the weak secondary; (nan, nan) when DR25 gives none."""
    if not (depth > 0 and err > 0 and sma > 0 and rp > 0 and ror > 0): return np.nan, np.nan
    d, e = depth * 1e-6, err * 1e-6; A = d * (sma / (rp * R_EARTH_AU)) ** 2
    # a ~ g^(1/3) R^(2/3) and Rp = ror R share the error of the stellar radius: cov(ln a, ln Rp) = 2/3 var(ln R)
    ea, ep, er = sma_err / sma, rp_err / rp, ror_err / ror; var = (e / d) ** 2 + 4 * ea ** 2 + 4 * ep ** 2 - 8 * 2 / 3 * max(ep ** 2 - er ** 2, 0)
    var = max(var, (e / d) ** 2 + 4 * er ** 2)
    T = d ** .25 * teff / np.sqrt(ror); eT = T * np.sqrt((.25 * e / d) ** 2 + (.5 * ror_err / ror) ** 2 + (teff_err / teff) ** 2)
    return (A - 1) / (A * np.sqrt(max(var, 1e-12))), (T - teq) / np.hypot(eT, teq_err)


# ---------------------------------------------------------------- entry point
# What changes between missions. pulses: trial durations (h). boundaries: times between segments, None to take them from the gaps.
# min_events: times that a secondary has to be seen. ror_depth, ror_snr: size of the planet in the DV fit over sqrt(depth), and its
# relative error times the MES: medians of the development sets (350 KOIs; 28 TOIs with 2 min data, which resolve the ingress better)
Mission = namedtuple("Mission", "pulses boundaries min_events ror_depth ror_snr")
KEPLER = Mission(KEPLER_PULSES, KEPLER_QUARTERS, 3, 1.043, 5.5)
TESS = Mission(PULSES, None, 2, 0.965, 1.5)
K2 = Mission(PULSES, None, 2, 1.043, 5.5)            # not compared with any reference


def planet_parameters(period, depth_ppm, mes, star, mission=KEPLER):
    """
    Planet and orbit with the error propagation of DV: exact for the star, the size of the planet approximated from the depth.
    :param star: dict with teff, radius (R_sun), mass (M_sun) and optionally teff_err, radius_err and logg_err (dex). An error
    that is missing or zero is replaced by 2 %, 10 % and 0.05 dex
    :return: the arguments of ``secondary_statistics`` that follow the depth and its error, or None without a star or a depth
    """
    teff, radius, mass = (float(star.get(k) or np.nan) for k in ("teff", "radius", "mass"))
    if not (np.isfinite([teff, radius, mass, depth_ppm]).all() and depth_ppm > 0):
        return None

    def error(key, default):
        value = star.get(key)
        return default if value is None or not np.isfinite(value) or value == 0 else abs(value)

    e_teff, e_radius = error("teff_err", .02 * teff) / teff, error("radius_err", .1 * radius) / radius
    e_gravity = error("logg_err", .05) * np.log(10)
    ror, e_ror = mission.ror_depth * np.sqrt(depth_ppm * 1e-6), min(mission.ror_snr / max(mes, 1), 1)
    sma = (mass * (period / 365.25) ** 2) ** (1 / 3)
    teq, rp = teff * .7 ** .25 * np.sqrt(radius * .00465047 / (2 * sma)), ror * radius * 109.1
    return dict(ror=ror, ror_err=e_ror * ror, sma=sma, sma_err=sma * np.hypot(e_gravity / 3, 2 / 3 * e_radius), rp=rp,
                rp_err=rp * np.hypot(e_ror, e_radius), teff=teff, teff_err=e_teff * teff, teq=teq,
                teq_err=teq * np.sqrt(e_teff ** 2 + (e_gravity / 6) ** 2 + (e_radius / 6) ** 2))


def _one_seed(args):
    time, flux, period, epoch, duration, depth_ppm, star, others, seed, mission = args
    curve = Curve(time, flux, seed, mission.boundaries).haircut()
    for other_period, other_epoch, other_duration in others:
        if abs(other_period - period) / period < 1e-3:
            continue
        curve.remove(in_transit(curve, other_period, other_epoch, other_duration * .75 + curve.cadence) & ~in_transit(curve, period, epoch, duration * .75))
    width = trial_width(duration * 24, curve.cadence, mission.pulses)
    secondary = weak_secondary(curve, period, epoch, width, mission.min_events)
    fap = bootstrap_model(curve, period, epoch, width)[3]
    mes = transit_mes(curve, period, epoch, width)
    planet = planet_parameters(period, depth_ppm, mes, star, mission)
    albedo, temperature = (np.nan, np.nan) if planet is None else secondary_statistics(secondary["depth"], secondary["err"], **planet)
    return dict(seed=seed, mes=mes, secondary_mes=secondary["mes"], bootstrap_fap=np.nan if fap is None else fap(mes),
                temp_stat=temperature, albedo_stat=albedo)


def _one_blas_thread_per_worker():
    from threadpoolctl import threadpool_limits
    threadpool_limits(limits=1, user_api="blas")


def dv_statistics(time, flux, period, epoch, duration, depth_ppm, star, others=(), seeds=5, cpus=1, mission=TESS):
    """
    The Data Validation statistics of one signal, one row per random seed of the gap filling.
    :param time: days, in any time system (BKJD for ``KEPLER``). Shorter cadences are binned to about 30 minutes
    :param flux: PDCSAP flux, not detrended: every segment is normalised and detrended here
    :param period: days. :param epoch: same system as time. :param duration: days. :param depth_ppm: depth of the transit
    :param star: see ``planet_parameters``
    :param others: (period, epoch, duration), in days, of the other signals of the star, which are removed
    :param mission: ``KEPLER``, ``K2`` or ``TESS``
    :param seeds: number of random seeds. :param cpus: seeds that run at the same time
    :return: list of dicts with mes, secondary_mes, bootstrap_fap, temp_stat and albedo_stat. The statistics have the sign of
    DR25: positive when the secondary is deeper than the planet allows, so more than 3 is the sign of an eclipsing binary (the
    ``albedo_stat`` of ``HabitabilityCalculator`` has the opposite sign)
    """
    jobs = [(np.asarray(time, float), np.asarray(flux, float), period, epoch, duration, depth_ppm, star, tuple(others), seed, mission)
            for seed in range(seeds)]
    if cpus > 1 and seeds > 1:
        with Pool(min(cpus, seeds), initializer=_one_blas_thread_per_worker) as pool:
            rows = pool.map(_one_seed, jobs)
    else:
        rows = [_one_seed(job) for job in jobs]
    for row in rows:
        logging.info("Data Validation statistics: %s", row)
    return rows
