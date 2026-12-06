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


def test_the_background_and_the_trend_of_every_pixel_are_removed():
    time, cube = _cube()
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert detrended.shape == cube.shape
    assert np.nanstd(detrended) < 0.01 * np.nanmedian(cube)
    # the raw pixels vary 20 % around their level
    assert np.nanstd(cube - np.nanmedian(cube, axis=0)) > 10 * np.nanstd(detrended)


def test_a_ramp_that_is_the_same_in_every_pixel_is_removed_even_when_it_is_sharp():
    time, cube = _cube()
    ramp = 5000 * np.exp(-(time - 13.5) ** 2 / (2 * 0.05 ** 2))  # a spike of scattered light of 2.4 h
    cube = cube + ramp[:, None, None]
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert np.nanmax(np.abs(detrended)) < 0.02 * np.nanmedian(cube)


def test_a_transit_survives_the_detrending():
    time, cube = _cube()
    in_transit = (time > 10) & (time < 10.08)  # 1.9 h
    depth = 0.01 * np.nanmedian(cube[:, 2, 2])
    cube[in_transit, 2, 2] *= 0.99
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert np.nanmedian(detrended[in_transit, 2, 2]) < -0.7 * depth
    assert abs(np.nanmedian(detrended[~in_transit, 2, 2])) < 0.1 * depth


def test_pixels_without_data_stay_empty_and_do_not_break_the_others():
    time, cube = _cube()
    cube[:, 0, 0] = np.nan
    detrended = Watson.detrend_pixel_cube(time, cube)
    assert np.isnan(detrended[:, 0, 0]).all()
    assert np.isfinite(detrended[:, 2, 2]).all()


def test_no_more_points_than_the_limit_are_drawn_and_the_dip_is_kept():
    time, cube = _cube(n_time=9000)
    detrended = Watson.detrend_pixel_cube(time, cube)
    deep = (time > 5) & (time < 5.2)
    detrended[deep, 3, 3] -= 300  # an eclipse in a neighbouring pixel, hundreds of sigma deep
    times, curves = Watson.clip_and_bin_pixel_cube(time, detrended, max_points=700)
    assert len(times) <= 700
    assert curves.shape == (len(times), 5, 5)
    assert np.nanmin(curves[:, 3, 3]) < -250  # not taken for an outlier
    assert np.nanmin(curves[:, 2, 2]) > -20


def test_upwards_outliers_are_clipped():
    time, cube = _cube()
    detrended = Watson.detrend_pixel_cube(time, cube)
    detrended[500, 2, 2] += 1000
    _, curves = Watson.clip_and_bin_pixel_cube(time, detrended, max_points=5000)
    assert np.nanmax(curves[:, 2, 2]) < 100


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


def test_the_limits_leave_out_the_isolated_points_but_keep_a_dip_that_lasts():
    rng = np.random.default_rng(5)
    y = 1 + 0.001 * rng.standard_normal(1000)
    y[[10, 500, 900]] = [0.5, 1.4, 0.4]  # the ramps at the border of an orbit: isolated points
    low, high = Watson.fov_pixel_limits(y)
    assert low > 0.99 and high < 1.01
    y[300:330] -= 0.02  # a dip of 30 points, 3 %: a transit or the eclipse of a neighbour
    low, high = Watson.fov_pixel_limits(y)
    assert low < 0.981


def test_the_limits_of_an_empty_or_flat_pixel_do_not_break_the_figure():
    assert Watson.fov_pixel_limits([np.nan, np.nan]) is None
    low, high = Watson.fov_pixel_limits(np.ones(50))
    assert low < 1 < high


def test_the_first_and_last_day_of_every_orbit_are_marked():
    time = np.concatenate([np.linspace(0, 12, 500), np.linspace(14, 26, 500)])  # a gap of 2 days
    edge = Watson.fov_edge_mask(time, gap_days=0.5, edge_days=1.0)
    assert edge[0] and edge[-1]
    assert edge[time <= 1.0].all() and edge[(time >= 11.0) & (time <= 12)].all()
    assert edge[(time >= 14) & (time <= 15)].all() and edge[time >= 25].all()
    assert not edge[(time > 2) & (time < 10)].any()
    assert not edge[(time > 16) & (time < 24)].any()


def test_the_scores_are_in_units_of_the_noise_of_every_pixel():
    rng = np.random.default_rng(11)
    curves = np.zeros((4000, 3, 3))
    curves[:, 0, 0] = rng.standard_normal(4000) * 1.0
    curves[:, 1, 1] = rng.standard_normal(4000) * 50.0  # a pixel 50 times noisier
    curves[:, 2, 2] = np.nan
    z = Watson.pixel_noise_scores(curves)
    assert z.shape == curves.shape
    assert np.nanstd(z[:, 0, 0]) == pytest.approx(1.0, abs=0.1)
    assert np.nanstd(z[:, 1, 1]) == pytest.approx(1.0, abs=0.1)  # the same scale for both
    assert np.isnan(z[:, 2, 2]).all()
    assert np.isnan(z[:, 0, 1]).all()  # a pixel with no scatter at all


def test_what_moves_most_of_the_field_at_once_is_a_glitch_and_what_moves_a_few_pixels_is_not():
    rng = np.random.default_rng(2)
    z = rng.standard_normal((300, 6, 6))
    z[100, :, :] -= 9  # the whole field at once
    z[200, 1, 1] -= 9  # one star
    z[250, 0:2, 0:2] -= 9  # a handful of pixels
    glitches = Watson.fov_common_glitches(z)
    assert glitches[100]
    assert not glitches[200] and not glitches[250]
    assert glitches.sum() == 1


def _best_of(function, repetitions=3):
    import time
    best = float("inf")
    for _ in range(repetitions):
        started = time.perf_counter()
        function()
        best = min(best, time.perf_counter() - started)
    return best


def _figure_of(tmp_path, n_time):
    time_axis, cube = _cube(n_time=n_time, rows=13, columns=13)
    aperture = np.zeros((13, 13), dtype=bool)
    aperture[6, 6] = True
    tpf = _Tpf(time_axis, cube)
    Watson.plot_tpf(tpf, 1, aperture, str(tmp_path))  # the first figure of a process pays for the imports
    assert not tpf.plotted_by_lightkurve
    return lambda: Watson.plot_tpf(tpf, 1, aperture, str(tmp_path))


@pytest.mark.perf
def test_the_figure_costs_less_than_a_subplot_per_pixel(tmp_path):
    """
    No limit in seconds, which would be a statement about the machine that runs the test. The figure is compared with
    the alternative that it replaced, measured in the same process and at the same moment, so that a slow or busy
    machine is slow for both: a figure with a subplot for each of the 169 pixels and nothing in them.
    """
    import matplotlib.pyplot as plt

    def subplot_per_pixel():
        figure, axes = plt.subplots(13, 13, figsize=(16, 8.6))
        figure.savefig(str(tmp_path / "grid.png"), dpi=110)
        plt.close(figure)

    figure_time = _best_of(_figure_of(tmp_path, 1200))
    grid_time = _best_of(subplot_per_pixel)
    assert figure_time < 0.7 * grid_time, f"the figure takes {figure_time:.2f} s, the empty grid of axes {grid_time:.2f} s"


@pytest.mark.perf
def test_ten_times_the_cadences_do_not_cost_ten_times_more(tmp_path):
    """The cadences are binned before they are drawn: the cost is the one of the figure and not of the data."""
    small = _best_of(_figure_of(tmp_path, 1200))
    large = _best_of(_figure_of(tmp_path, 12000))
    assert large < 6 * small, f"ten times the cadences cost {large / small:.1f} times"


def test_the_decomposition_of_the_common_modes_runs_with_one_blas_thread_and_leaves_the_others_as_they_were(monkeypatch):
    threadpoolctl = pytest.importorskip("threadpoolctl")
    seen = []
    real_svd = np.linalg.svd

    def svd(*args, **kwargs):
        seen.append([library["num_threads"] for library in threadpoolctl.threadpool_info()
                     if library["user_api"] == "blas"])
        return real_svd(*args, **kwargs)
    monkeypatch.setattr(np.linalg, "svd", svd)
    before = [library["num_threads"] for library in threadpoolctl.threadpool_info() if library["user_api"] == "blas"]
    time_axis, cube = _cube(rows=5, columns=5)
    Watson.detrend_pixel_cube(time_axis, cube)
    after = [library["num_threads"] for library in threadpoolctl.threadpool_info() if library["user_api"] == "blas"]
    assert seen and all(threads == [1] * len(threads) for threads in seen)
    assert after == before
