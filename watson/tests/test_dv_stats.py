"""The statistics of the Data Validation (watson/dv_stats.py) against cases with a known answer (offline)."""
import logging

import numpy as np
import pandas as pd
import pytest

from watson import dv_stats as K
from watson.watson import Watson

PERIOD, EPOCH, WIDTH, NOISE, CADENCE = 11.3, 135.0, 12, 1e-4, K.LONG_CADENCE
STAR = dict(teff=5772.0, teff_err=100.0, radius=1.0, radius_err=0.05, mass=1.0, logg_err=0.05)


def kepler_curve(depth=0.0, secondary=0.0, seed=1):
    time = np.arange(K.KEPLER_QUARTERS[0] + 1, K.KEPLER_QUARTERS[6], CADENCE)
    time = time[np.abs(time[:, None] - K.KEPLER_QUARTERS).min(axis=1) > 0.5]

    def near(epoch):
        return np.abs((time - epoch + PERIOD / 2) % PERIOD - PERIOD / 2) < WIDTH * CADENCE / 2

    flux = 1 + NOISE * np.random.default_rng(seed).normal(size=len(time))
    return time, flux - depth * near(EPOCH) - secondary * near(EPOCH + 4), near(EPOCH).sum()


def test_the_wavelet_filter_is_orthonormal_and_reconstructs():
    assert (K.H0 ** 2).sum() == pytest.approx(1)
    x = np.random.default_rng(1).normal(size=4096)
    assert np.allclose(K.iowt(K.owt(x)), x, atol=1e-8)


@pytest.mark.integration
def test_white_noise_gives_unit_statistics_and_the_injected_mes_is_recovered():
    time, flux, points = kepler_curve(depth=NOISE)
    curve = K.Curve(time, flux)
    statistics = K.Statistics(curve, WIDTH)
    ses = (statistics.corr / np.where(statistics.norm > 0, statistics.norm, 1))[curve.weight]
    assert abs(ses.mean()) < 0.1 and ses.std() == pytest.approx(1, abs=0.1)
    assert K.transit_mes(curve, PERIOD, EPOCH, WIDTH) == pytest.approx(np.sqrt(points), rel=0.15)


@pytest.mark.integration
def test_the_secondary_is_found_where_it_was_injected():
    time, flux, _ = kepler_curve(depth=1e-3, secondary=1e-4)
    found = K.weak_secondary(K.Curve(time, flux), PERIOD, EPOCH, WIDTH)
    assert found["phase"] == pytest.approx(4, abs=0.15) and found["depth"] == pytest.approx(100, rel=0.3)


@pytest.mark.integration
def test_a_deep_secondary_fails_and_a_planet_passes_with_the_sign_of_dr25():
    binary, planet = (K.dv_statistics(*kepler_curve(1e-3, secondary)[:2], PERIOD, EPOCH, WIDTH * CADENCE, 1000, STAR,
                                             seeds=1, mission=K.KEPLER)[0] for secondary in (5e-4, 0.0))
    assert binary["albedo_stat"] > 3 and binary["temp_stat"] > 3
    assert not planet["albedo_stat"] > 3 and planet["bootstrap_fap"] < 1e-10


@pytest.mark.integration
def test_the_values_do_not_depend_on_the_number_of_processes():
    time, flux, _ = kepler_curve(1e-3)
    one, two = (K.dv_statistics(time, flux, PERIOD, EPOCH, WIDTH * CADENCE, 1000, STAR, seeds=2, cpus=cpus, mission=K.KEPLER)
                for cpus in (1, 2))
    pd.testing.assert_frame_equal(pd.DataFrame(one), pd.DataFrame(two))


def sectors(start, minutes, number=2, depth=2e-3, secondary=0.0, noise=1e-3):
    """TESS-like sectors of 27 days with a pause of one day in the middle, a jump of flux between them and the noise per point."""
    time = np.concatenate([start + 28 * s + np.arange(a, a + 12.5, minutes / 1440) for s in range(number) for a in (0, 13.5)])

    def near(epoch):
        return np.abs((time - epoch + 1.5) % 3 - 1.5) < 0.0625

    flux = 1 + noise * np.random.default_rng(2).normal(size=len(time)) - depth * near(start + 1) - secondary * near(start + 2.2)
    return time, flux * (1000 + 300 * ((time - start) // 28))


@pytest.mark.integration
@pytest.mark.parametrize("minutes, bins", ((20 / 60, 88), (2, 15), (200 / 60, 9), (10, 3), (30, 1)))
def test_any_cadence_and_any_future_date_give_the_same_grid_and_segments(minutes, bins):
    """No list of sectors: a start 30 years after the launch works as today, and so does a cadence that nobody has used."""
    for start in (1325.0, 1325.0 + 30 * 365.25):
        curve = K.Curve(*sectors(start, minutes))
        assert len(curve.quarters) == 4 and curve.cadence == pytest.approx(bins * minutes / 1440, rel=1e-6)
        assert abs(np.median(curve.y[~curve.gap])) < 1e-3  # the jump between sectors is gone


@pytest.mark.integration
def test_a_tess_binary_fails_and_a_planet_passes_in_a_future_sector():
    start, star = 12000.0, dict(STAR)
    binary, planet = (K.dv_statistics(*sectors(start, 2, secondary=s), 3.0, start + 1, 0.125, 2000, star, seeds=1)[0]
                      for s in (1e-3, 0.0))
    assert binary["albedo_stat"] > 3 and binary["temp_stat"] > 3
    assert not planet["albedo_stat"] > 3 and planet["bootstrap_fap"] < 1e-7 and planet["mes"] > 7


def test_too_few_points_use_the_simpler_methods_with_the_error_in_the_log(tmp_path, caplog):
    pd.DataFrame(dict(time=np.arange(1500, 1501, 0.02), flux=1.0)).to_csv(tmp_path / "lc.csv", index=False)
    star = pd.DataFrame([dict(Teff_star=5772.0, R_star=1.0, M_star=1.0)])
    with caplog.at_level(logging.ERROR):
        assert Watson.compute_dv_stats(str(tmp_path), "TIC 1", str(tmp_path / "lc.csv"), 3.0, 1501.0, 120, 1.0, star) is None
    assert "simpler methods" in caplog.text and not (tmp_path / "dv_stats.csv").exists()


@pytest.mark.integration
def test_the_metrics_of_a_kepler_star_come_from_the_curve_before_the_detrending(tmp_path, monkeypatch):
    time, flux, _ = kepler_curve(1e-3, 5e-4)
    pd.DataFrame(dict(time=time, flux=flux, flux_err=NOISE)).to_csv(tmp_path / "lc_0.csv", index=False)
    pd.DataFrame(dict(time=time, flux=kepler_curve(1e-3)[1], flux_err=NOISE)).to_csv(tmp_path / "lc_2.csv", index=False)
    star = {"M_star": 1.0, "R_star": 1.0, "Teff_star": 5772.0, "radius": 1.0, "mass": 1.0, "logg_err": 0.05}
    star.update({f"{k}_{e}": v for k, v in (("M_star", .05), ("R_star", .05), ("Teff_star", 100.)) for e in ("lerr", "uerr")})
    pd.DataFrame([star]).to_csv(tmp_path / "star.csv", index=False)
    monkeypatch.setattr(Watson, "plot_all_folded_cadences", staticmethod(lambda *a, **k: {}))
    monkeypatch.setattr(Watson, "plot_folded_curve", staticmethod(lambda *a, **k: (50.0, 20.0, 0.99)))
    monkeypatch.setattr(Watson, "compute_bootstrap_fap", staticmethod(lambda *a, **k: 0.5))
    Watson(str(tmp_path), str(tmp_path))._Watson__process(
        "KIC 1", PERIOD, EPOCH, WIDTH * CADENCE * 1440, 1.0, 0.05, 0.03, 20.0, 2, str(tmp_path / "lc_2.csv"),
        str(tmp_path / "no.csv"), str(tmp_path / "no"), str(tmp_path / "no.yaml"), star_file=str(tmp_path / "star.csv"),
        legacy_report=False)
    metrics = pd.read_csv(tmp_path / "metrics.csv").set_index("metric")
    rows = pd.read_csv(tmp_path / "dv_stats.csv")
    for name in ("bootstrap_fap", "temp_stat", "albedo_stat"):
        assert metrics.loc[name, "score"] == pytest.approx(rows[name].mean())
    # the secondary is only in the curve before the detrending
    assert metrics.loc["albedo_stat", "score"] > 3 and int(metrics.loc["albedo_stat", "passed"]) == 0
