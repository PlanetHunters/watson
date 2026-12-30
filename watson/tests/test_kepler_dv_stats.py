"""The statistics of the Kepler Data Validation (watson/kepler_dv_stats.py) against cases with a known answer (offline)."""
import inspect
import logging

import numpy as np
import pandas as pd
import pytest

from watson import kepler_dv_stats as K
from watson.watson import Watson

PERIOD, EPOCH, WIDTH, NOISE = 11.3, 135.0, 12, 1e-4
STAR = dict(teff=5772.0, teff_err=100.0, radius=1.0, radius_err=0.05, mass=1.0, logg_err=0.05)


def kepler_curve(depth=0.0, secondary=0.0, seed=1):
    cadence = np.concatenate([np.arange(a, b + 1) for a, b in K.QUARTERS[1:7]])
    time = cadence * K.CADENCE + K.T_CADENCE0

    def near(epoch):
        return np.abs((time - epoch + PERIOD / 2) % PERIOD - PERIOD / 2) < WIDTH * K.CADENCE / 2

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
    binary, planet = (K.kepler_dv_statistics(*kepler_curve(1e-3, secondary)[:2], PERIOD, EPOCH, WIDTH * K.CADENCE, 1000, STAR,
                                             seeds=1)[0] for secondary in (5e-4, 0.0))
    assert binary["albedo_stat"] > 3 and binary["temp_stat"] > 3
    assert not planet["albedo_stat"] > 3 and planet["bootstrap_fap"] < 1e-10


@pytest.mark.integration
def test_the_values_do_not_depend_on_the_number_of_processes():
    time, flux, _ = kepler_curve(1e-3)
    one, two = (K.kepler_dv_statistics(time, flux, PERIOD, EPOCH, WIDTH * K.CADENCE, 1000, STAR, seeds=2, cpus=cpus)
                for cpus in (1, 2))
    pd.testing.assert_frame_equal(pd.DataFrame(one), pd.DataFrame(two))


def test_only_kepler_long_cadence_is_accepted():
    time = kepler_curve()[0]
    assert K.is_kepler_long_cadence("KIC", time)
    assert not K.is_kepler_long_cadence("TIC", time)
    assert not K.is_kepler_long_cadence("KIC", time[0] + np.arange(5000) * K.CADENCE / 30)  # short cadence


def test_other_missions_fall_back_with_a_warning(tmp_path, caplog):
    pd.DataFrame(dict(time=np.arange(1500, 1520, 0.02), flux=1.0)).to_csv(tmp_path / "lc.csv", index=False)
    with caplog.at_level(logging.WARNING):
        assert Watson.compute_kepler_dv_stats(str(tmp_path), "TIC 1", str(tmp_path / "lc.csv"), 3.0, 1501.0, 120, 1.0,
                                              pd.DataFrame([dict()])) is None
    assert "Kepler long-cadence" in caplog.text and not (tmp_path / "kepler_dv_stats.csv").exists()


@pytest.mark.integration
@pytest.mark.parametrize("mode", ("watson", "kepler"))
def test_the_mode_decides_what_the_metrics_have(tmp_path, monkeypatch, mode):
    time, flux, _ = kepler_curve(1e-3, 5e-4)
    pd.DataFrame(dict(time=time, flux=flux, flux_err=NOISE)).to_csv(tmp_path / "lc.csv", index=False)
    star = {"M_star": 1.0, "R_star": 1.0, "Teff_star": 5772.0, "radius": 1.0, "mass": 1.0, "logg_err": 0.05}
    star.update({f"{k}_{e}": v for k, v in (("M_star", .05), ("R_star", .05), ("Teff_star", 100.)) for e in ("lerr", "uerr")})
    pd.DataFrame([star]).to_csv(tmp_path / "star.csv", index=False)
    monkeypatch.setattr(Watson, "plot_all_folded_cadences", staticmethod(lambda *a, **k: {}))
    monkeypatch.setattr(Watson, "plot_folded_curve", staticmethod(lambda *a, **k: (50.0, 20.0, 0.99)))
    monkeypatch.setattr(Watson, "compute_bootstrap_fap", staticmethod(lambda *a, **k: 0.5))
    Watson(str(tmp_path), str(tmp_path))._Watson__process(
        "KIC 1", PERIOD, EPOCH, WIDTH * K.CADENCE * 1440, 1.0, 0.05, 0.03, 20.0, 1, str(tmp_path / "lc.csv"),
        str(tmp_path / "no.csv"), str(tmp_path / "no"), str(tmp_path / "no.yaml"), star_file=str(tmp_path / "star.csv"),
        legacy_report=False, dv_stats_mode=mode)
    metrics = pd.read_csv(tmp_path / "metrics.csv").set_index("metric")
    assert (tmp_path / "kepler_dv_stats.csv").exists() == (mode == "kepler")
    if mode == "kepler":
        rows = pd.read_csv(tmp_path / "kepler_dv_stats.csv")
        for name in ("bootstrap_fap", "temp_stat", "albedo_stat"):
            assert metrics.loc[name, "score"] == pytest.approx(rows[name].mean())
        assert metrics.loc["albedo_stat", "score"] > 3 and int(metrics.loc["albedo_stat", "passed"]) == 0
    else:
        assert metrics.loc["bootstrap_fap", "score"] == 0.5


def test_the_default_mode_is_the_one_of_watson_and_a_wrong_one_is_an_error(tmp_path):
    for call in (Watson.vetting, Watson.vetting_with_data):
        assert inspect.signature(call).parameters["dv_stats_mode"].default == "watson"
    with pytest.raises(ValueError, match="dv_stats_mode"):
        Watson(str(tmp_path), str(tmp_path)).vetting("KIC 1", 1.0, 1.0, 60, 1.0, 0.1, [1], dv_stats_mode="dr25")
