"""Vetting metrics and TRICERATOPS regression tests on synthetic light curves (offline)."""
import inspect

import numpy as np
import pandas as pd
import pytest
import triceratops.triceratops as tr
from lcbuilder.star.HabitabilityCalculator import HabitabilityCalculator
from lcbuilder.star.starinfo import StarInfo
from lightkurve import TessLightCurve

import watson.watson as watson_mod
from watson.watson import Watson

pytestmark = pytest.mark.integration


def light_curve(depth, period, cadence_minutes=30, secondary=0.0, noise=5e-4, seed=0):
    rng = np.random.default_rng(seed)
    time = np.arange(1500, 1527, cadence_minutes / 1440)
    phase = np.abs((time - 1501 + period / 2) % period - period / 2)
    flux = 1 - depth * (phase < 0.06) - secondary * (np.abs(phase - period / 2) < 0.06)
    return time, flux + rng.normal(0, noise, time.size)


@pytest.mark.parametrize("depth, significant", ((0, False), (2e-3, True)))
def test_bootstrap_fap_tells_noise_from_transits(depth, significant):
    time, flux = light_curve(depth, 5.0)
    np.random.seed(0)
    fap = Watson.compute_bootstrap_fap(
        time,
        flux,
        5.0,
        0.12,
        StarInfo(radius=1.0, mass=1.0),
        np.full(time.size, 5e-4),
        bootstrap_scenarios=10,
    )
    assert (fap <= 0.1) == significant


def test_masked_candidates_keep_the_flux_errors_and_the_secondary(tmp_path):
    time, flux = light_curve(1e-2, 3.0, secondary=4e-3)
    lc_file = tmp_path / "lc_0.csv"
    pd.DataFrame(dict(time=time, flux=flux, flux_err=5e-4)).to_csv(lc_file, index=False)
    lc, _, _, _ = Watson.initialize_lc_and_tpfs(
        "TIC 1",
        str(lc_file),
        str(tmp_path / "no"),
        str(tmp_path / "no"),
        [dict(P=7.7, T0=1503.3, D=300)],
    )
    assert np.all(np.isfinite(lc.flux_err.value))
    _, secondary_snr, _ = Watson.plot_folded_curve(
        str(tmp_path), "TIC 1", lc, 3.0, 1501.0, 0.12 * 1440, 1e-2, 0.1, 10.0
    )
    assert secondary_snr > 3


def _write_star_csv(path):
    pd.DataFrame(
        [
            dict(
                obj_id="TIC 1",
                R_star=1.0,
                R_star_lerr=0.05,
                R_star_uerr=0.05,
                M_star=1.0,
                M_star_lerr=0.05,
                M_star_uerr=0.05,
                Teff_star=5772.0,
                Teff_star_lerr=50.0,
                Teff_star_uerr=50.0,
                Teff=5772.0,
                radius=1.0,
                mass=1.0,
            )
        ]
    ).to_csv(path, index=False)


def test_albedo_units_and_secondary_depth_err(tmp_path, monkeypatch):
    time, flux = light_curve(1e-2, 3.0, cadence_minutes=2, secondary=5e-3, noise=1e-3, seed=0)
    lc_file = tmp_path / "lc_0.csv"
    star_file = tmp_path / "params_star.csv"
    pd.DataFrame(dict(time=time, flux=flux, flux_err=1e-3)).to_csv(lc_file, index=False)
    _write_star_csv(star_file)

    captured = {}
    orig_calc_albedo = HabitabilityCalculator.calculate_albedo

    def spy_albedo(self, sec_depth, sec_lerr, sec_uerr, period, p_lerr, p_uerr, m, m_l, m_u, rp, rp_l, rp_u):
        captured["rp"] = rp
        captured["sec_depth_err"] = sec_lerr
        return orig_calc_albedo(
            self, sec_depth, sec_lerr, sec_uerr, period, p_lerr, p_uerr, m, m_l, m_u, rp, rp_l, rp_u
        )

    monkeypatch.setattr(HabitabilityCalculator, "calculate_albedo", spy_albedo)
    monkeypatch.setattr(Watson, "plot_all_folded_cadences", staticmethod(lambda *a, **k: {}))
    monkeypatch.setattr(Watson, "plot_folded_curve", staticmethod(lambda *a, **k: (50.0, 20.0, 0.99)))
    monkeypatch.setattr(Watson, "compute_bootstrap_fap", staticmethod(lambda *a, **k: 0.0))

    Watson(str(tmp_path), str(tmp_path))._Watson__process(
        "TIC 1",
        3.0,
        1501.0,
        0.12 * 1440,
        10.0,
        0.05,
        0.1,
        8.8,
        1,
        str(lc_file),
        str(tmp_path / "no.csv"),
        str(tmp_path / "no"),
        str(tmp_path / "no.yaml"),
        star_file=str(star_file),
        bootstrap_scenarios=1,
        legacy_report=False,
    )
    metrics = pd.read_csv(tmp_path / "metrics.csv").set_index("metric")
    assert captured["rp"] == pytest.approx(0.1, rel=0.05)
    assert captured["sec_depth_err"] < 2e-4
    assert int(metrics.loc["albedo_stat", "passed"]) == 0


@pytest.mark.parametrize("seed", range(4))
def test_folded_curve_of_long_cadences(tmp_path, seed):
    period = 6.5 + seed / 2
    time, flux = light_curve(3e-3, period, seed=seed)
    lc = TessLightCurve(time=time, flux=flux, flux_err=np.full(time.size, 5e-4))
    snr, _, correlation = Watson.plot_folded_curve(
        str(tmp_path), "TIC 1", lc, period, 1501.0, 0.12 * 1440, 3e-3, 0.05, 15.0
    )
    assert snr > 3 and -1 <= correlation <= 1


def test_source_offset_applies_cos_dec(tmp_path, monkeypatch):
    time, flux = light_curve(5e-3, 3.0, cadence_minutes=30, seed=0)
    lc = TessLightCurve(time=time, flux=flux, flux_err=np.full(time.size, 5e-4))
    star_file = tmp_path / "params_star.csv"
    _write_star_csv(star_file)

    ra_fov, dec_fov = 100.0, 66.0
    true_sep_deg = 15.0 / 3600.0
    offset_ra = ra_fov + true_sep_deg / np.cos(np.radians(dec_fov))

    monkeypatch.setattr(Watson, "initialize_lc_and_tpfs", staticmethod(lambda *a, **k: (lc, None, None, [object()])))
    monkeypatch.setattr(Watson, "plot_all_folded_cadences", staticmethod(lambda *a, **k: {}))
    monkeypatch.setattr(Watson, "plot_folded_curve", staticmethod(lambda *a, **k: (20.0, 0.5, 0.99)))
    monkeypatch.setattr(Watson, "compute_bootstrap_fap", staticmethod(lambda *a, **k: 0.0))
    monkeypatch.setattr(
        Watson,
        "plot_folded_tpfs",
        staticmethod(lambda *a, **k: (offset_ra, dec_fov, 0.006, 15.0, 10.0, 1.0, 0.1, 0.2, 0.2)),
    )

    Watson(str(tmp_path), str(tmp_path))._Watson__process(
        "TIC 1",
        3.0,
        1501.0,
        0.12 * 1440,
        5.0,
        0.05,
        0.07,
        8.8,
        1,
        str(tmp_path / "lc_0.csv"),
        str(tmp_path / "no.csv"),
        str(tmp_path / "no"),
        str(tmp_path / "no.yaml"),
        ra_fov=ra_fov,
        dec_fov=dec_fov,
        star_file=str(star_file),
        bootstrap_scenarios=1,
        legacy_report=False,
    )
    metrics = pd.read_csv(tmp_path / "metrics.csv").set_index("metric")
    assert metrics.loc["transit_offset_pos", "score"] == pytest.approx(true_sep_deg, rel=1e-3)


@pytest.mark.parametrize("scenarios", (2, 6))
def test_execute_triceratops_supports_arbitrary_scenario_counts(tmp_path, monkeypatch, scenarios):
    time, flux = light_curve(5e-3, 3.0, cadence_minutes=30, seed=0)
    lc_file = tmp_path / "lc_0.csv"
    star_file = tmp_path / "params_star.csv"
    pd.DataFrame(dict(time=time, flux=flux, flux_err=5e-4)).to_csv(lc_file, index=False)
    _write_star_csv(star_file)
    (tmp_path / "apertures.yaml").write_text("sectors:\n  1:\n    - [0, 0]\n")

    class FakeTarget:
        def __init__(self, ID, mission, sectors):
            self.ID = ID
            self.stars = pd.DataFrame([dict(ID=str(ID), Tmag=10.0, mass=1.0, rad=1.0, Teff=5772.0)])
            self.trilegal_fname = "cached.csv"

        def plot_field(self, **kwargs):
            pass

        def calc_depths(self, depth, apertures):
            pass

        def plot_fits(self, **kwargs):
            pass

    probs_df = pd.DataFrame([dict(ID=1, scenario="TP", prob=0.9), dict(ID=1, scenario="EB", prob=0.1)])
    one_result = (
        0.1,
        0.01,
        0.05,
        0.02,
        0.1,
        0.05,
        0.02,
        probs_df,
        np.array([1.0, 1.0]),
        np.array([0.4, 0.4]),
        np.array([0.2, 0.2]),
        np.array([0.0, 0.5]),
        np.array([0.0, 0.1]),
    )
    captured_target = {}

    monkeypatch.setattr(
        watson_mod.TesscutClass,
        "get_sectors",
        lambda self, objectname: [{"sector": 1}],
    )
    monkeypatch.setattr(tr, "target", FakeTarget)
    monkeypatch.setattr(Watson, "_Watson__fetch_trilegal_once", staticmethod(lambda target: None))
    def fake_validate_scenarios(inputs, cpus):
        captured_target["target"] = inputs[0].target
        return [one_result for _ in inputs]

    monkeypatch.setattr(
        Watson,
        "_Watson__validate_scenarios",
        staticmethod(fake_validate_scenarios),
    )
    monkeypatch.setattr(Watson, "plot_triceratops_output", staticmethod(lambda *a, **k: None))

    Watson(str(tmp_path), str(tmp_path)).execute_triceratops(
        1,
        str(tmp_path),
        "TIC 1",
        [1],
        str(lc_file),
        5.0,
        3.0,
        1501.0,
        0.12 * 1440,
        0.07,
        8.8,
        50,
        scenarios,
        "values_snr",
        None,
        None,
        [],
        str(star_file),
        False,
        None,
        False,
    )
    assert captured_target["target"].u1 == pytest.approx([0.4, 0.4])


def test_triceratops_sigma_mode_defaults_to_values_snr():
    assert inspect.signature(Watson.vetting).parameters["triceratops_sigma_mode"].default == "values_snr"
    assert inspect.signature(Watson.vetting_with_data).parameters["triceratops_sigma_mode"].default == "values_snr"


@pytest.mark.parametrize("secondary, passed", ((0.0, 1), (5e-3, 0)))
def test_only_an_albedo_above_one_fails(tmp_path, monkeypatch, secondary, passed):
    time, flux = light_curve(1e-2, 3.0, cadence_minutes=2, secondary=secondary, noise=1e-3)
    pd.DataFrame(dict(time=time, flux=flux, flux_err=1e-3)).to_csv(tmp_path / "lc_0.csv", index=False)
    _write_star_csv(tmp_path / "params_star.csv")
    monkeypatch.setattr(Watson, "plot_all_folded_cadences", staticmethod(lambda *a, **k: {}))
    monkeypatch.setattr(Watson, "plot_folded_curve", staticmethod(lambda *a, **k: (50.0, 20.0, 0.99)))
    monkeypatch.setattr(Watson, "compute_bootstrap_fap", staticmethod(lambda *a, **k: 0.0))
    Watson(str(tmp_path), str(tmp_path))._Watson__process(
        "TIC 1", 3.0, 1501.0, 0.12 * 1440, 10.0, 0.05, 0.1, 8.8, 1, str(tmp_path / "lc_0.csv"), str(tmp_path / "no.csv"),
        str(tmp_path / "no"), str(tmp_path / "no.yaml"), star_file=str(tmp_path / "params_star.csv"), legacy_report=False)
    metrics = pd.read_csv(tmp_path / "metrics.csv").set_index("metric")
    assert int(metrics.loc["albedo_stat", "passed"]) == passed
    assert (metrics.loc["albedo_stat", "score"] > 3) == (not passed)  # the sign of DR25
