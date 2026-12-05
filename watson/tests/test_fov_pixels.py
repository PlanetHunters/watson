import os
import types

import numpy as np
import pytest

from watson.watson import Watson


def _cube(n_time=2000, rows=5, columns=5, seed=3):
    rng = np.random.default_rng(seed)
    time = np.linspace(0, 27, n_time)
    base = 1000 + 500 * rng.random((rows, columns))
    ramp = 1 + 0.2 * np.exp(-time / 1.5)[:, None, None] + 0.02 * np.sin(2 * np.pi * time / 9)[:, None, None]
    cube = base[None] * ramp * (1 + 0.001 * rng.standard_normal((n_time, rows, columns)))
    return time, cube


def test_the_trend_of_every_pixel_is_removed():
    time, cube = _cube()
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert detrended.shape == cube.shape
    assert np.nanstd(detrended) < 0.002
    # the raw pixels vary 20 %
    assert np.nanstd(cube / np.nanmedian(cube, axis=0)) > 10 * np.nanstd(detrended)


def test_a_transit_survives_the_detrending():
    time, cube = _cube()
    in_transit = (time > 10) & (time < 10.08)  # 1.9 h
    cube[in_transit, 2, 2] *= 0.99
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert np.nanmedian(detrended[in_transit, 2, 2]) < 0.992
    assert np.nanmedian(detrended[~in_transit, 2, 2]) == pytest.approx(1.0, abs=0.001)


def test_pixels_without_data_stay_empty_and_do_not_break_the_others():
    time, cube = _cube()
    cube[:, 0, 0] = np.nan
    cube[:, 1, 1] = 0
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert np.isnan(detrended[:, 0, 0]).all()
    assert np.isnan(detrended[:, 1, 1]).all()
    assert np.isfinite(detrended[:, 2, 2]).all()


def test_no_more_points_than_the_limit_are_drawn_and_the_dip_is_kept():
    time, cube = _cube(n_time=9000)
    detrended = Watson.detrend_pixel_cube(time, cube)
    deep = (time > 5) & (time < 5.2)
    detrended[deep, 3, 3] *= 0.7  # an eclipse in a neighbouring pixel, 30 % deep, 300 sigma
    times, curves = Watson.clip_and_bin_pixel_cube(time, detrended, max_points=700)
    assert len(times) <= 700
    assert curves.shape == (len(times), 5, 5)
    assert np.nanmin(curves[:, 3, 3]) < 0.75  # not taken for an outlier
    assert np.nanmin(curves[:, 2, 2]) > 0.99


def test_upwards_outliers_are_clipped():
    time, cube = _cube()
    detrended = Watson.detrend_pixel_cube(time, cube)
    detrended[500, 2, 2] = 3.0
    _, curves = Watson.clip_and_bin_pixel_cube(time, detrended, max_points=5000)
    assert np.nanmax(curves[:, 2, 2]) < 1.1


class _Tpf:
    def __init__(self, time, cube, broken=False):
        self.time = types.SimpleNamespace(value=time)
        self.flux = types.SimpleNamespace(value=cube)
        self.targetid = "TIC 1"
        self.column, self.row = 100, 200
        self.plotted_by_lightkurve = False
        self.broken = broken

    def _parse_aperture_mask(self, aperture):
        if self.broken:
            raise RuntimeError("lightkurve changed")
        return aperture

    def plot_pixels(self, aperture_mask=None):
        import matplotlib.pyplot as plt
        self.plotted_by_lightkurve = True
        plt.figure()


def test_the_figure_is_written(tmp_path):
    time, cube = _cube()
    aperture = np.zeros((5, 5), dtype=bool)
    aperture[2, 2] = True
    tpf = _Tpf(time, cube)
    Watson.plot_tpf(tpf, 7, aperture, str(tmp_path))
    assert os.path.getsize(tmp_path / "fov_Flux_pixels[7].png") > 1000
    assert not tpf.plotted_by_lightkurve


def test_if_the_detrended_figure_fails_it_is_drawn_as_before(tmp_path):
    time, cube = _cube()
    tpf = _Tpf(time, cube, broken=True)
    Watson.plot_tpf(tpf, 7, np.zeros((5, 5), dtype=bool), str(tmp_path))
    assert tpf.plotted_by_lightkurve
    assert (tmp_path / "fov_Flux_pixels[7].png").exists()
