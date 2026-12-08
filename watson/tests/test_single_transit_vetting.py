import os

import numpy as np
import pandas as pd
import pytest

from watson import single_transit_vetting as sts
from watson.landscape_report import BAD, GOLD, OK
from watson.single_transit_vetting import SingleTransitEvent, Star

T0, DUR_H, DEPTH = 1500.0, 3.0, 0.004


def _frame(seed=1, depth=DEPTH, t0=T0, background_bump=0.0, extra_transits=(), span=(1490.0, 1515.0),
           cadence_d=2 / 1440):
    rng = np.random.default_rng(seed)
    t = np.arange(*span, cadence_d)
    t = t[(t < 1501.8) | (t > 1503.2)]                           # an orbit gap
    box = np.zeros_like(t)
    for tc in (t0,) + tuple(extra_transits):
        box += (np.abs(t - tc) < DUR_H / 48).astype(float)
    sap_star = 1000.0 * (1 - depth * box) + rng.normal(0, 0.5, len(t))
    bkg = 200.0 + rng.normal(0, 0.1, len(t))
    # an object in the background pixels: the background is over-estimated and its subtraction makes a dip
    bkg_estimate = bkg + background_bump * 1000.0 * (np.abs(t - t0) < DUR_H / 48)
    sap = sap_star + bkg - bkg_estimate
    frame = pd.DataFrame({"time": t, "flux": sap / np.median(sap), "sap_flux": sap, "sap_bkg": bkg_estimate,
                          "centroid_x": 50 + rng.normal(0, 1e-3, len(t)), "centroid_y": 60 + rng.normal(0, 1e-3, len(t)),
                          "motion_x": rng.normal(0, 1e-3, len(t)), "motion_y": rng.normal(0, 1e-3, len(t)),
                          "sector": 10})
    return frame


def _event(**kw):
    values = dict(object_id="TIC 1", t0=T0, duration_h=DUR_H, depth_ppt=1e3 * DEPTH, snr_red=12.0, shape_dbic=60.0,
                  centroid_p=0.4, motion_depth_fraction=1.0)
    values.update(kw)
    return SingleTransitEvent(**values)


def test_sheet_is_written_offline_as_pdf_and_png(tmp_path):
    frame = _frame()
    for name in ("sheet.pdf", "sheet.png"):
        path = sts.single_transit_sheet(_event(), frame, str(tmp_path / name), star=Star(tmag=10.0), online=False)
        assert path == str(tmp_path / name)
        assert os.path.getsize(path) > 10_000
    assert not [p for p in os.listdir(tmp_path) if p.endswith(".tmp")]


def test_background_check_tells_a_real_dip_from_an_over_subtracted_background():
    real = sts.background_check(_frame(), _event())
    assert real["sap_depth"] == pytest.approx(DEPTH, rel=0.15)
    assert real["raw_depth"] == pytest.approx(DEPTH, rel=0.25)          # the star itself dims
    fake = sts.background_check(_frame(depth=0.0, background_bump=DEPTH), _event())
    assert fake["sap_depth"] == pytest.approx(DEPTH, rel=0.15)
    assert abs(fake["raw_depth"]) < 0.3 * DEPTH                         # nothing left with the background added back
    assert fake["fraction"] == pytest.approx(1.0, abs=0.2)


def test_background_chip_is_red_for_an_asteroid_like_event_and_green_for_a_transit():
    limits = sts.LIMITS
    fake_event = _event(background_fraction=1.0, background_flux_p=1e-4)
    fake = sts._chip_background(fake_event, sts.background_check(_frame(depth=0, background_bump=DEPTH), fake_event),
                                limits)
    assert fake.color == BAD
    real_event = _event(background_fraction=0.02, background_flux_p=0.6)
    real = sts._chip_background(real_event, sts.background_check(_frame(), real_event), limits)
    assert real.color == OK
    # a background change far above the depth (scattered light) is only a warning
    assert sts._chip_background(_event(background_fraction=6.0, background_flux_p=1e-3), None, limits).color == GOLD


def test_alternative_models_prefer_the_transit_for_a_box_and_the_step_for_a_step():
    x = np.linspace(-12, 12, 600)
    rng = np.random.default_rng(3)
    box = 1 - 0.005 * (np.abs(x) < DUR_H / 2) + rng.normal(0, 5e-4, len(x))
    models = sts.alternative_models(x, box, DUR_H)
    assert min(models, key=lambda k: models[k][1]) == "transit"
    step = 1 - 0.005 * (x > 0.5) + rng.normal(0, 5e-4, len(x))
    models = sts.alternative_models(x, step, DUR_H)
    assert models["step"][1] < models["transit"][1]


def test_period_scan_finds_the_other_transit_and_excludes_short_periods():
    frame = _frame(extra_transits=(T0 + 9.0,), span=(1494.5, 1515.0))   # T0 - 9 and T0 + 18 without data
    scan = sts.period_scan(frame, _event(), 1.0, 100.0, 1500)
    assert scan is not None
    p, status = scan["periods"], scan["status"]
    assert status[np.argmin(np.abs(p - 9.0))] == 2                       # predicts the second dip
    assert np.all(status[(p > 1.0) & (p < 2.0)] == 1)                    # flat epochs exclude short periods
    assert any(abs(t - (T0 + 9.0)) < 0.1 for t in scan["dips"])
    assert status[p > 30].min() == 0                                     # long periods: no other epoch with data


def test_gap_distance_is_measured_when_not_given():
    frame = _frame()
    chip = sts._chip_gap(_event(t0=1501.7), frame, sts.LIMITS)           # just before the orbit gap
    assert chip.color == BAD
    assert sts._chip_gap(_event(), frame, sts.LIMITS).color == OK


def test_asteroid_chip_uses_the_closest_approach_during_the_transit():
    star = Star(ra=10.0, dec=0.0)
    objects = pd.DataFrame({"name": ["Rock"], "ra": [10.0 + 20 * 21 / 3600], "dec": [0.0], "v": [14.0]})
    objects = sts._with_separation(objects, star)
    assert sts._chip_asteroids(star, objects, sts.LIMITS).color == OK            # 20 px at mid-transit
    track = {"Rock": {"ra": np.array([]), "dec": np.array([]), "min_sep_px": 1.2}}
    assert sts._chip_asteroids(star, objects, sts.LIMITS, track).color == BAD    # but crosses the star


def test_sheet_never_raises(tmp_path):
    assert sts.single_transit_sheet(_event(), pd.DataFrame({"time": [], "flux": []}), str(tmp_path / "a.pdf"),
                                    online=False) in (None, str(tmp_path / "a.pdf"))
    assert sts.single_transit_sheet({"t0": 1.0}, _frame(), str(tmp_path / "b.pdf"), online=False) is None
    minimal = _frame()[["time", "flux"]]
    assert sts.single_transit_sheet(_event(), minimal, str(tmp_path / "c.pdf"), online=False) == str(tmp_path / "c.pdf")


def test_event_from_a_moriarty_row():
    row = pd.Series({"object_id": "TIC 5", "t0": 2000.0, "duration_h": 2.0, "depth_ppt": 1.5, "snr_red": np.nan,
                     "background_fraction": 0.7, "unrelated": 3})
    event = SingleTransitEvent.from_row(row)
    assert event.object_id == "TIC 5" and event.background_fraction == 0.7 and np.isnan(event.snr_red)


def test_cutout_analysis_with_constant_sky_ignores_a_sky_change():
    n, size = 300, 15
    t = np.linspace(T0 - 0.5, T0 + 0.5, n)
    yy, xx = np.mgrid[:size, :size]
    star_image = 500 * np.exp(-((xx - 7) ** 2 + (yy - 7) ** 2) / 2.0)
    sky = 100 + 20 * (np.abs(t - T0) < DUR_H / 48)          # the sky pixels brighten during the "event" only
    cube = np.array([star_image + s for s in sky])
    cube[:, 7, 7] += 0                                       # the star does not change

    class Wcs:
        def all_world2pix(self, ra, dec, origin):
            return 7.0, 7.0

    cutout = {"time": t, "flux": cube, "quality": np.zeros(n, int), "wcs": Wcs()}
    result = sts.cutout_analysis(cutout, _event(), Star(ra=1.0, dec=1.0))
    # with a constant sky the aperture sees the sky change as a brightening, never as a transit-like dip
    assert result["depth"] < 0


def _pages(path):
    import re
    return len(re.findall(rb"/Type\s*/Page[^s]", open(path, "rb").read()))


def test_report_has_a_summary_and_one_page_per_event(tmp_path):
    frames = {"TIC 1": _frame(), "TIC 2": _frame(seed=2, depth=0.0, background_bump=DEPTH)}
    events = [_event(), _event(t0=1508.0, snr_red=6.0),
              _event(object_id="TIC 2", background_fraction=1.0, background_flux_p=1e-4)]
    path = sts.single_transit_report(events, frames, str(tmp_path / "report.pdf"), online=False)
    assert path == str(tmp_path / "report.pdf")
    assert _pages(path) == 1 + 3


def test_report_puts_the_most_worrying_event_first_and_survives_a_missing_star(tmp_path):
    frames = {"TIC 1": _frame(), "TIC 2": _frame(seed=2, depth=0.0, background_bump=DEPTH)}
    clean = _event()
    fake = _event(object_id="TIC 2", background_fraction=1.0, background_flux_p=1e-4, gap_distance_d=0.1)
    orphan = _event(object_id="TIC 3")
    prepared = [sts.prepare_sheet(e, frames[e.object_id], online=False) for e in (clean, fake)]
    assert sts._severity(sts.chips_of(prepared[1])) > sts._severity(sts.chips_of(prepared[0]))
    path = sts.single_transit_report([clean, fake, orphan], frames, str(tmp_path / "r.pdf"), online=False)
    assert _pages(path) == 1 + 3


def test_draw_sheet_returns_a_figure_a_host_can_add_to_its_own_pdf(tmp_path):
    from matplotlib.backends.backend_pdf import PdfPages
    inputs = sts.prepare_sheet(_event(), _frame(), online=False)
    with PdfPages(tmp_path / "host.pdf") as pdf:
        pdf.savefig(sts.draw_sheet(inputs, page_note="candidate 1"))
        pdf.savefig(sts.draw_sheet(inputs, page_note="candidate 2"))
    assert _pages(str(tmp_path / "host.pdf")) == 2


def test_centroid_and_pointing_are_measured_by_the_sheet_when_missing():
    frame = _frame()
    clean = sts._chip_centroid(_event(centroid_p=np.nan), sts.LIMITS, frame)
    assert clean.color == OK and "sheet" in clean.note
    shifted = frame.copy()
    inside = np.abs(shifted["time"] - T0) < DUR_H / 48
    shifted.loc[inside, "centroid_x"] += 0.02                     # the light centre moves during the dip
    assert sts._chip_centroid(_event(centroid_p=np.nan), sts.LIMITS, shifted).color == GOLD
    assert sts._chip_motion(_event(motion_depth_fraction=np.nan), sts.LIMITS, frame).color == OK
    jitter = frame.copy()                                        # a dip made by the pointing
    jitter["motion_x"] = 0.0
    jitter.loc[inside, "motion_x"] = 1.0
    jitter["flux"] = 1 - DEPTH * jitter["motion_x"] + np.random.default_rng(5).normal(0, 5e-4, len(jitter))
    assert sts._chip_motion(_event(motion_depth_fraction=np.nan), sts.LIMITS, jitter).color == BAD


def _cube_with_dip(dip_x, dip_y, depth=0.05, n=400, size=15, seed=2):
    rng = np.random.default_rng(seed)
    t = np.linspace(T0 - 0.6, T0 + 0.6, n)
    yy, xx = np.mgrid[:size, :size]
    psf = lambda x0, y0, f: f * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * 0.9 ** 2))
    target = psf(7.0, 7.0, 5000.0)
    other = psf(dip_x, dip_y, 400.0) if (dip_x, dip_y) != (7.0, 7.0) else 0 * target
    in_transit = np.abs(t - T0) < DUR_H / 48
    cube = []
    for k in range(n):
        frame = target + other + 50.0
        if in_transit[k]:
            frame = frame - (depth * (other if np.any(other) else target))
        cube.append(frame + rng.normal(0, 3.0, (size, size)))

    class Wcs:
        def all_world2pix(self, ra, dec, origin):
            return (7.0, 7.0) if np.isclose(ra, 1.0) else (dip_x, dip_y)
    return {"time": t, "flux": np.array(cube), "quality": np.zeros(n, int), "wcs": Wcs()}


def test_dip_location_is_green_on_target_and_red_on_a_neighbour():
    star = Star(ra=1.0, dec=1.0, tmag=10.0)
    on = sts.cutout_analysis(_cube_with_dip(7.0, 7.0, depth=0.004), _event(), star)
    assert on["location"]["offset_px"] < 0.1
    assert sts._chip_location(on, None, star, sts.LIMITS).color == OK
    neighbours = pd.DataFrame({"ID": [1, 2], "ra": [1.0, 2.0], "dec": [1.0, 2.0], "Tmag": [10.0, 13.0],
                               "sep_px": [0.0, 1.5]})
    off = sts.cutout_analysis(_cube_with_dip(8.5, 7.0, depth=0.15), _event(), star)
    chip = sts._chip_location(off, neighbours, star, sts.LIMITS)
    assert abs(off["location"]["x"] - 8.5) < 0.2 and off["location"]["sigma"] > 3
    assert chip.color == BAD and "2 T13.0" in chip.note


def test_dip_location_uses_the_target_position_not_a_centroid_pulled_by_a_brighter_neighbour():
    cut = _cube_with_dip(7.0, 7.0, depth=0.004)
    size = cut["flux"].shape[1]
    yy, xx = np.mgrid[:size, :size]
    cut["flux"] = cut["flux"] + 20000.0 * np.exp(-((xx - 8.2) ** 2 + (yy - 7.0) ** 2) / (2 * 0.9 ** 2))
    star = Star(ra=1.0, dec=1.0, tmag=10.0)
    res = sts.cutout_analysis(cut, _event(), star)
    assert res["location"]["offset_oot_px"] > 0.5          # the out-of-transit centroid is pulled to the neighbour
    assert sts._chip_location(res, None, star, sts.LIMITS).color == OK


def test_dip_location_is_amber_when_a_source_away_from_the_fit_dims_more():
    cut = _cube_with_dip(7.0, 7.0, depth=0.002)
    size = cut["flux"].shape[1]
    yy, xx = np.mgrid[:size, :size]
    far = 3000.0 * np.exp(-((xx - 12.0) ** 2 + (yy - 12.0) ** 2) / (2 * 0.9 ** 2))
    inside = np.abs(cut["time"] - T0) < DUR_H / 48
    cut["flux"] = cut["flux"] + far[None] * (1 - 0.1 * inside[:, None, None])
    star = Star(ra=1.0, dec=1.0, tmag=10.0)
    res = sts.cutout_analysis(cut, _event(), star)
    chip = sts._chip_location(res, None, star, sts.LIMITS)
    assert chip.color == GOLD and chip.short == "elsewhere"


def test_policy_keeps_red_for_mandatory_filters_and_turns_optional_red_into_strong_amber():
    chips = [sts.Chip("S/N red", "3.0", BAD), sts.Chip("Dip location", "1.2 px", BAD, "on TIC 2"),
             sts.Chip("Centroids", "p 0.4", OK)]
    out = sts.apply_policy(chips)
    assert [c.color for c in out] == [BAD, GOLD, OK]
    assert out[1].note == "strong: on TIC 2"


def test_sheet_chips_follow_the_policy_for_a_neighbour_dip():
    star = Star(ra=1.0, dec=1.0, tmag=10.0)
    neighbours = pd.DataFrame({"ID": [1, 2], "ra": [1.0, 2.0], "dec": [1.0, 2.0], "Tmag": [10.0, 13.0],
                               "sep_px": [0.0, 1.5]})
    analysis = sts.cutout_analysis(_cube_with_dip(8.5, 7.0, depth=0.15), _event(), star)
    chips = sts.build_chips(_event(max_score=0.95, cadence_s=120.0, selection="kept", status="candidate"), star,
                            _frame(), None, None, neighbours, analysis, None, None, sts.LIMITS)
    by_title = {c.title: c for c in chips}
    assert all(c.color != BAD for c in chips if c.title not in sts.MANDATORY)
    assert by_title["Network"].color == OK and by_title["Rules"].color == OK
    assert any(c.color == GOLD and c.note.startswith("strong") for c in chips)


def test_network_chip_is_amber_below_the_calibrated_threshold_of_its_cadence():
    limits = sts.LIMITS
    assert sts._chip_network(_event(max_score=0.7, cadence_s=120.0), limits).color == GOLD
    assert sts._chip_network(_event(max_score=0.7, cadence_s=1800.0), limits).color == OK
    assert sts._chip_network(_event(max_score=0.5, cadence_s=1800.0), limits).color == GOLD
    assert sts._chip_network(_event(max_score=0.92, cadence_s=200.0), limits).color == OK


def test_rules_chip_is_red_when_an_a_priori_rule_or_the_fit_rejects_the_event():
    assert sts._chip_rules(_event(selection="gaps")).color == BAD
    assert sts._chip_rules(_event(selection="kept", status="incomplete_transit")).color == BAD
    assert sts._chip_rules(_event(selection="kept", status="candidate")).color == OK
    assert sts._chip_rules(_event()).title == "Rules"


def test_background_added_back_alone_is_only_amber():
    event = _event(background_fraction=0.9, background_flux_p=0.5)
    check = {"fraction": 0.9, "sap_depth": 4.0, "raw_depth": 0.4}
    assert sts._chip_background(event, check, sts.LIMITS).color == GOLD


def test_a_host_report_takes_the_rows_the_cards_table_and_the_figures(tmp_path):
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    good = _event(max_score=0.95, cadence_s=120.0, selection="kept", status="candidate")
    bad = _event(object_id="TIC 2", max_score=0.6, cadence_s=120.0, selection="gaps", snr_red=3.0)
    lost = _event(object_id="TIC 3")
    rows = sts.prepare_report([good, bad, lost], {"TIC 1": _frame(), "TIC 2": _frame(seed=2)}, online=False)
    table = sts.cards_table(rows)
    assert list(table["object_id"]) == ["TIC 2", "TIC 1", "TIC 3"]          # most worrying first, unprepared last
    assert list(table["verdict"]) == ["red", "green", "grey"]
    assert {"network_colour", "rules_colour", "s_n_red_value", "shape_dbic_colour"} <= set(table.columns)
    path = tmp_path / "host.pdf"
    with PdfPages(path) as pdf:
        cover = Figure()
        cover.text(.5, .5, "host cover")
        pdf.savefig(cover)
        figures = list(sts.report_figures(rows, title="host"))
        for fig in figures:
            pdf.savefig(fig)
    assert len(figures) == 1 + 3 and path.stat().st_size > 0


def test_report_writes_the_cards_csv(tmp_path):
    out = sts.single_transit_report([_event(max_score=0.95, cadence_s=120.0)], {"TIC 1": _frame()},
                                    str(tmp_path / "r.pdf"), online=False, cards_csv=str(tmp_path / "cards.csv"))
    assert out and (tmp_path / "cards.csv").exists()
    assert "verdict" in pd.read_csv(tmp_path / "cards.csv").columns


def test_headerless_sheet_and_summary_images_for_a_host_page(tmp_path):
    import io
    rows = sts.prepare_report([_event(max_score=0.95, cadence_s=120.0)], {"TIC 1": _frame()}, online=False)
    figures = list(sts.report_figures(rows, header=False))
    texts = [t.get_text() for fig in figures for t in fig.texts]
    assert not any(t.startswith("Single-transit vetting sheet") or t == "Single-transit candidates" for t in texts)
    buffer = sts.figure_image(figures[1], io.BytesIO())
    assert buffer.getvalue()[:4] == b"\x89PNG"
    assert sts.CARD_COLOURS["red"] == BAD and sts.CARD_COLOURS["amber"] == GOLD


def _write_tpf(path, depth=DEPTH, size=11, sector=10, cadence_d=2 / 1440, ra=10.0, dec=20.0, seed=3):
    """A small SPOC-like target pixel file: background-subtracted FLUX + FLUX_BKG, the WCS in the aperture extension."""
    from astropy.io import fits
    from astropy.wcs import WCS
    rng = np.random.default_rng(seed)
    t = np.arange(T0 - 1.0, T0 + 1.0, cadence_d)
    yy, xx = np.mgrid[:size, :size]
    c = (size - 1) / 2
    star = 5000.0 * np.exp(-((xx - c) ** 2 + (yy - c) ** 2) / (2 * 0.9 ** 2))
    dip = 1 - depth * (np.abs(t - T0) < DUR_H / 48)
    flux = dip[:, None, None] * star[None] + rng.normal(0, 2.0, (len(t), size, size))
    bkg = np.full((len(t), size, size), 50.0)
    columns = [fits.Column("TIME", "D", array=t), fits.Column("FLUX", f"{size * size}E", dim=f"({size},{size})",
                                                               array=flux.astype(np.float32)),
               fits.Column("FLUX_BKG", f"{size * size}E", dim=f"({size},{size})", array=bkg.astype(np.float32)),
               fits.Column("QUALITY", "J", array=np.zeros(len(t), int))]
    pixels = fits.BinTableHDU.from_columns(columns, name="PIXELS")
    pixels.header["TSTART"], pixels.header["TSTOP"] = float(t[0]), float(t[-1])
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crval = [ra, dec]
    wcs.wcs.crpix = [c + 1, c + 1]
    wcs.wcs.cdelt = [-21 / 3600, 21 / 3600]
    aperture = fits.ImageHDU(np.ones((size, size), np.int32), header=wcs.to_header(), name="APERTURE")
    primary = fits.PrimaryHDU()
    primary.header["SECTOR"] = sector
    fits.HDUList([primary, pixels, aperture]).writeto(path)
    return path


def test_local_pixel_files_are_indexed_by_their_headers_and_chosen_by_time(tmp_path):
    from astropy.io import fits
    _write_tpf(str(tmp_path / "SPOC_120_s0010_tp.fits"))
    fits.PrimaryHDU(np.zeros((3, 3))).writeto(str(tmp_path / "not_pixels.fits"))
    index = sts.pixel_files(str(tmp_path))
    assert [os.path.basename(e["path"]) for e in index] == ["SPOC_120_s0010_tp.fits"]
    assert index[0]["sector"] == 10 and index[0]["start"] < T0 < index[0]["stop"]
    assert sts.pixel_file_at(index, T0)["sector"] == 10
    assert sts.pixel_file_at(index, T0 + 30) is None
    assert sts.pixel_file_at(index, T0 + 30, sector=10)["sector"] == 10
    cutout = sts.read_pixel_file(index[0]["path"])
    assert cutout["source"] == "TPF" and cutout["cadence_s"] == pytest.approx(120, rel=1e-3)
    assert np.nanmin(cutout["flux"]) > 40                                      # the background is added back


def test_sheet_uses_a_local_pixel_file_offline_and_names_its_source(tmp_path):
    directory = tmp_path / "tpfs"
    directory.mkdir()
    _write_tpf(str(directory / "SPOC_120_s0010_tp.fits"))
    star = Star(ra=10.0, dec=20.0)
    inputs = sts.prepare_sheet(_event(), _frame(), star=star, online=False, pixels=[str(directory)])
    assert inputs.analysis is not None and inputs.analysis["source"] == "TPF"
    assert inputs.analysis["depth"] == pytest.approx(DEPTH, rel=0.3)
    chip = [c for c in sts.chips_of(inputs) if c.title == "Pixel photometry"][0]
    assert "TPF 120 s" in chip.note
    without = sts.prepare_sheet(_event(), _frame(), star=star, online=False)
    assert without.analysis is None
    rows = sts.prepare_report([_event()], {"TIC 1": _frame()}, stars={"TIC 1": star}, online=False,
                              pixels={"TIC 1": [str(directory)]})
    assert rows[0][1].analysis["source"] == "TPF"
    assert "pixel_photometry_colour" in sts.cards_table(rows).columns
