# from __future__ import print_function, absolute_import, division
import base64
import contextlib
import copy
import logging
import multiprocessing
import pickle
import shutil
import traceback
import requests
import zipfile
import io

from astroquery.mast import TesscutClass
from exoml.iatson.IATSON_planet import IATSON_planet
from exoml.ml.model.base_model import HyperParams
from foldedleastsquares.stats import spectra
from lcbuilder.objectinfo.preparer.mission_data_preparer import MissionDataPreparer
from lcbuilder.star.starinfo import StarInfo
from openai import OpenAI
import numpy as np
np.int = int
import scipy.integrate
scipy.integrate.trapz = np.trapz
import triceratops.triceratops as tr
import triceratops.funcs as trilegal_funcs
from triceratops.triceratops import target
from uncertainties import ufloat

from watson.data_validation_report.DvrPreparer import DvrPreparer

import warnings
from itertools import chain
import PIL
import batman
import foldedleastsquares
import lcbuilder
import lightkurve
from lightkurve import MPLSTYLE, KeplerLightCurve
import numpy as np
import matplotlib
import matplotlib.patches
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PatchCollection
import matplotlib.gridspec as gridspec
import yaml
from astropy.timeseries.periodograms import BoxLeastSquares
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy import units as u
from lcbuilder.constants import CUTOUT_SIZE, LIGHTKURVE_CACHE_DIR
from lcbuilder.helper import LcbuilderHelper
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.MissionObjectInfo import MissionObjectInfo
from lcbuilder.photometry.aperture_extractor import ApertureExtractor
from lcbuilder.star.EpicStarCatalog import EpicStarCatalog
from lcbuilder.star.HabitabilityCalculator import HabitabilityCalculator
from lcbuilder.star.KicStarCatalog import KicStarCatalog
from lcbuilder.star.TicStarCatalog import TicStarCatalog
from lightkurve import TessLightCurve, TessTargetPixelFile, KeplerTargetPixelFile
from matplotlib import patches
from scipy import stats, ndimage
from scipy.stats import pearsonr

from watson import constants
import pandas as pd
import os

from watson.neighbours import CreateStarCsvInput, create_star_csv, NeighbourInput, get_neighbour_lc
from watson.report import Report


class SingleTransitProcessInput:
    """Input container for parallel single-transit folded TPF processing."""

    def __init__(self, data_dir, id, index, lc_file, lc_data_file, tpfs_dir, apertures,
                                         transit_times, depth, duration, period, rp_rstar, a_rstar, transits_mask):
        """Initialize input parameters for single-transit processing.

        Parameters
        ----------
        data_dir : str
            Output directory for results.
        id : str
            Target identifier.
        index : int
            Index of the TPF in the sector list.
        lc_file : str
            Path to the light curve CSV file.
        lc_data_file : str
            Path to the light curve data CSV file.
        tpfs_dir : str
            Directory containing target pixel files.
        apertures : dict
            Aperture masks per sector.
        transit_times : array-like
            List of transit midpoint times.
        depth : float
            Transit depth in ppt.
        duration : float
            Transit duration in minutes.
        period : float
            Orbital period in days.
        rp_rstar : float
            Planet-to-star radius ratio.
        a_rstar : float
            Semi-major axis in stellar radii.
        transits_mask : list
            List of transit masks to apply.
        """
        self.data_dir = data_dir
        self.id = id
        self.index = index
        self.lc_file = lc_file
        self.lc_data_file = lc_data_file
        self.tpfs_dir = tpfs_dir
        self.apertures = apertures
        self.transit_times = transit_times
        self.depth = depth
        self.duration = duration
        self.period = period
        self.rp_rstar = rp_rstar
        self.a_rstar = a_rstar
        self.transits_mask = transits_mask


class FovProcessInput:
    """Input container for parallel field-of-view plot generation."""

    def __init__(self, save_dir, mission, tic, cadence, ra, dec, sectors, source, apertures, tpf_source, target_title):
        """Initialize input parameters for FOV processing.

        Parameters
        ----------
        save_dir : str
            Directory to save output plots.
        mission : str
            Mission name (e.g. ``'TESS'``, ``'Kepler'``, ``'K2'``).
        tic : int
            Target identifier (TIC, KIC, or EPIC).
        cadence : int
            Cadence in seconds.
        ra : float
            Right ascension in degrees.
        dec : float
            Declination in degrees.
        sectors : list of int
            Sectors, quarters, or campaigns to process.
        source : str
            Data source (e.g. ``'tpf'`` or ``'tesscut'``).
        apertures : dict
            Aperture masks per sector.
        tpf_source : object
            TPF download source object.
        target_title : str
            Display title for the target.
        """
        self.save_dir = save_dir
        self.mission = mission
        self.tic = tic
        self.cadence = cadence
        self.ra = ra
        self.dec = dec
        self.sectors = sectors
        self.source = source
        self.apertures = apertures
        self.tpf_source = tpf_source
        self.target_title = target_title


class Watson:
    """
    Provides transiting candidate vetting information like centroids and spaceship motion, momentum dumps, neighbours
    curves inspection and more to give a deeper insight on the quality of the candidate signal.
    """
    def __init__(self, object_dir, output_dir):
        """Initialize a Watson vetting instance.

        Parameters
        ----------
        object_dir : str or None
            Directory for object input data. Uses current working directory if None.
        output_dir : str
            Directory for output results and plots.
        """
        self.object_dir = os.getcwd() if object_dir is None else object_dir
        self.data_dir = output_dir
        if not isinstance(logging.root, logging.RootLogger):
            logging.root = logging.RootLogger(logging.INFO)

    def vetting(self, id, period, t0, duration, depth, depth_err, sectors, rp_rstar=None, a_rstar=None, cpus=None,
                cadence=[], author=[], lc_file=None, lc_data_file=None, tpfs_dir=None, apertures_file=None,
                create_fov_plots=False, cadence_fov=None, ra=None, dec=None, transits_list=None,
                v=None, j=None, h=None, k=None, clean=True, transits_mask=None,
                star_file=None, iatson_enabled=False, iatson_inputs_save=False, gpt_enabled=False, gpt_api_key=None,
                only_summary=False, bootstrap_scenarios=100, triceratops_bins=100, triceratops_scenarios=5,
                triceratops_curve_file=None, triceratops_contrast_curve_file=None,
                 triceratops_additional_stars_file=None, triceratops_sigma_mode='values_snr',
                 triceratops_ignore_ebs=False, triceratops_resolved_companion=None,
                 triceratops_ignore_background_stars=False,
                 main_fit_dir=None, odd_fit_dir=None, even_fit_dir=None,
                 triceratops_external_lc_files=None, triceratops_filt_lcs=None, legacy_report=False,
                 dv_stats_mode='watson'):
        """
        Launches the whole vetting procedure that ends up with a validation report
        :param id: the target star id
        :param period: the period of the candidate in days
        :param t0: the epoch in days
        :param duration: the duration of the transit of the candidate in minutes
        :param depth: the depth of the transit of the candidate in ppts
        :param sectors: sectors/quarters/campaigns to be used
        :param rp_rstar: Rp / Rstar
        :param a_rstar: Semi-major axis / Rstar
        :param cpus: number of cpus to be used
        :param cadence: the cadence to be used to download data, in seconds
        :param author: the list of authors
        :param lc_file: the file containing the curve
        :param lc_data_file: the file containing the raw curve and the motion, centroids and quality flags
        :param tpfs_dir: the directory containing the tpf files
        :param apertures_file: the file containing the map of sectors->apertures
        :param create_fov_plots: whether to generate Field Of View plots.
        :param cadence_fov: the cadence to use to download fov_plots
        :param ra: the RA to use to download fov_plots
        :param dec: the DEC to use to download fov_plots
        :param transits_list: a list of dictionaries with shape: {'t0': value, 'depth': value, 'depth_err': value}
        :param v: star V magnitude
        :param j: star J magnitude
        :param h: star H magnitude
        :param k: star K magnitude
        :param clean: whether to clean all the pngs created for the final pdfs
        :param transits_mask: array with shape [{P:period, T0:t0, D:d}, ...] to use for transits masking before vetting
        :param star_file: the file contianing the star info
        :param iatson_enabled: whether the cross validation deep learning model should be run
        :param iatson_inputs_save: whether the iatson input values plots should be stored
        :param gpt_enabled: whether gpt analysis should be done
        :param gpt_api_key: gpt api key
        :param only_summary: whether only summary report should be created
        :param bootstrap_scenarios: number of bootstrap scenarios
        :param main_fit_dir: directory containing allesfitter results for the main fit (all transits)
        :param odd_fit_dir: directory containing allesfitter results for odd transits only
        :param even_fit_dir: directory containing allesfitter results for even transits only
        :param legacy_report: whether to build the old portrait report (one page per single transit, plus a summary
        report) instead of the compact landscape one. The landscape report ignores ``only_summary``.
        :param dv_stats_mode: how bootstrap_fap, temp_stat and albedo_stat are measured. 'watson' (default): the methods of
        WATSON, for any mission. 'kepler': the algorithms of the Kepler DR25 Data Validation, whose values trained WATSON-NET,
        with their sign (an albedo_stat above 3 fails). Only for Kepler long cadence and with the PDCSAP flux in ``lc_file``;
        any other data falls back to 'watson' with a warning
        """
        if dv_stats_mode not in ('watson', 'kepler'):
            raise ValueError(f"dv_stats_mode has to be 'watson' or 'kepler', not {dv_stats_mode!r}")
        logging.info("------------------")
        logging.info("Candidate info")
        logging.info("------------------")
        logging.info("Id: %.s", id)
        logging.info("Period (d): %.2f", period)
        logging.info("Epoch (d): %.2f", t0)
        logging.info("Duration (min): %.2f", duration)
        logging.info("Depth (ppt): %.2f +- %.2f", depth, depth_err)
        if rp_rstar is not None:
            logging.info("Rp_Rstar: %.4f", rp_rstar)
        if a_rstar is not None:
            logging.info("a_Rstar: %.2f", a_rstar)
        logging.info("Sectors: %s", sectors)
        if self.data_dir != self.object_dir and os.path.exists(self.data_dir) or os.path.isdir(self.data_dir):
            shutil.rmtree(self.data_dir)
        os.mkdir(self.data_dir)
        lc_builder = LcBuilder()
        if transits_mask is None:
            transits_mask = []
        if rp_rstar is None:
            rp_rstar = np.sqrt(depth / 1000)
        lc_build = None
        original_lc_file = self.object_dir + "/lc.csv"
        if lc_file is None or lc_data_file is None:
            lc_build = lc_builder.build(MissionObjectInfo(sectors, id, cadence=cadence, author=author,
                                                          high_rms_enabled=False, initial_transit_mask=transits_mask),
                                        self.data_dir)
            lc_build.lc_data.to_csv(self.object_dir + "/lc_data.csv")
            lc_file = original_lc_file
            lc_data_file = self.object_dir + "/lc_data.csv"
            if star_file is None:
                star_file = self.object_dir + '/params_star.csv'
        if a_rstar is None and lc_build is None:
            raise ValueError("You need to define a_rstar if you are providing the lc_file and lc_data_file")
        if a_rstar is None:
            a_rstar = HabitabilityCalculator().calculate_semi_major_axis(period, 0, 0, lc_build.star_info.mass, 0, 0)[0]
        if tpfs_dir is None:
            tpfs_dir = self.object_dir + "/tpfs/"
        if apertures_file is None:
            apertures_file = self.object_dir + "/apertures.yaml"
        # if star_file is None:
        #     mission, mission_prefix, _ = MissionDataPreparer.parse_object_id(id)
        #     pixel_size = LcbuilderHelper.mission_pixel_size(mission)
        #     star_file = create_star_csv(CreateStarCsvInput(lc_file, mission, id, pixel_size, 50,
        #                                        None, KicStarCatalog() if 'KIC' in id else TicStarCatalog(),
        #                                        self.data_dir))
        try:
            def run_triceratops():
                try:
                    self.execute_triceratops(cpus, self.data_dir, id, sectors,
                                             lc_file if triceratops_curve_file is None else triceratops_curve_file,
                                             depth, period, t0, duration, rp_rstar, a_rstar, triceratops_bins,
                                             triceratops_scenarios, triceratops_sigma_mode,
                                             triceratops_contrast_curve_file, triceratops_additional_stars_file,
                                             transits_mask=transits_mask,
                                             star_file=star_file,
                                             ignore_ebs=triceratops_ignore_ebs,
                                             resolved_companion=triceratops_resolved_companion,
                                             ignore_background_stars=triceratops_ignore_background_stars,
                                             external_lc_files=triceratops_external_lc_files,
                                             filt_lcs=triceratops_filt_lcs)
                except Exception as e:
                    traceback.print_exc()
            # The validation (TRILEGAL web service, simulations) and the plots and networks of the rest of the
            # vetting do not need each other until the report. They run at the same time: the validation in a
            # process of its own, which writes only to its own directory.
            triceratops_process = Watson.__start_in_process(run_triceratops)
            try:
                if sectors is not None:
                    DvrPreparer().retrieve(id, sectors, self.data_dir)
                transits_list_t0s, summary_list_t0s_indexes = self.__process(id, period, t0, duration, depth, depth_err, rp_rstar, a_rstar,
                                                                     cpus, lc_file, lc_data_file, tpfs_dir,
                                                                     apertures_file, create_fov_plots, cadence_fov, ra,
                                                                     dec, transits_list, transits_mask, sectors,
                                                                     star_file=star_file, iatson_enabled=iatson_enabled,
                                                                     iatson_inputs_save=iatson_inputs_save,
                                                                     gpt_enabled=gpt_enabled, gpt_api_key=gpt_api_key,
                                                                             only_summary=only_summary,
                                                                             bootstrap_scenarios=bootstrap_scenarios,
                                                                             main_fit_dir=main_fit_dir,
                                                                             odd_fit_dir=odd_fit_dir,
                                                                             even_fit_dir=even_fit_dir,
                                                                             legacy_report=legacy_report,
                                                                             dv_stats_mode=dv_stats_mode)
            finally:
                if triceratops_process is not None:
                    triceratops_process.join()
            Watson.compute_bayesian_fpp(self.data_dir)
            if legacy_report or not self.__landscape_report(id, ra, dec, t0, period, duration, depth, transits_list,
                                                            v, j, h, k, lc_file, lc_data_file, tpfs_dir,
                                                            apertures_file, star_file, transits_mask):
                self.report(id, ra, dec, t0, period, duration, depth, transits_list_t0s, summary_list_t0s_indexes,
                            v, j, h, k, os.path.exists(tpfs_dir), only_summary=only_summary)
            if clean:
                for filename in os.listdir(self.data_dir):
                    if not os.path.isdir(self.data_dir + '/' + filename) and not filename.endswith(".pdf") and not filename.endswith(".csv"):
                        os.remove(self.data_dir + "/" + filename)
                triceratops_dir = self.data_dir + '/triceratops/'
                for filename in os.listdir(triceratops_dir):
                    if not os.path.isdir(triceratops_dir + filename) and not filename.endswith(".csv"):
                        os.remove(triceratops_dir + filename)

        except Exception as e:
            traceback.print_exc()

    ON_TARGET_PLANET_SCENARIOS = {"TP", "PTP", "DTP"}
    BAYESIAN_NFPP_SCENARIOS = {"NEB", "NEBx2P", "NTP"}

    @staticmethod
    def _apply_bayesian_update(nn_score: float, scenarios_df: pd.DataFrame,
                               training_planet_fraction: float = 0.1) -> tuple:
        """
        Core Bayesian update: apply Watson-NET score as a direct boost
        to TRICERATOPS scenario probabilities.

        Uses the NN score directly — no training-set prior correction.
        The score p_NN acts as a weight for planet scenarios and
        (1 - p_NN) for false positive scenarios.

        :param nn_score: Watson-NET calibrated probability in [0, 1]
        :param scenarios_df: DataFrame with columns 'scenario' and 'prob'
        :return: (combined_fpp, combined_nfpp, updated_scenarios_df)
        """
        nn_score = float(np.clip(nn_score, 1e-6, 1 - 1e-6))
        planet_likelihood = nn_score
        fp_likelihood = 1.0 - nn_score
        df = scenarios_df.copy()
        is_on_target_planet = df['scenario'].isin(Watson.ON_TARGET_PLANET_SCENARIOS)
        df.loc[is_on_target_planet, 'prob'] = df.loc[is_on_target_planet, 'prob'] * planet_likelihood
        df.loc[~is_on_target_planet, 'prob'] = df.loc[~is_on_target_planet, 'prob'] * fp_likelihood
        prob_sum = df['prob'].sum()
        if prob_sum > 0:
            df['prob'] = df['prob'] / prob_sum
        else:
            df['prob'] = 1.0 / len(df)
        combined_fpp = 1.0 - df.loc[is_on_target_planet, 'prob'].sum()
        combined_nfpp = df.loc[df['scenario'].isin(Watson.BAYESIAN_NFPP_SCENARIOS), 'prob'].sum()
        return combined_fpp, combined_nfpp, df

    @staticmethod
    def compute_bayesian_fpp(data_dir: str) -> None:
        """
        Combines Watson-NET NN score with TRICERATOPS scenario probabilities
        using the score as a direct boost (no training-set prior correction)
        and saves the result to {data_dir}/triceratops/bayesian_fpp.csv.

        Reads:
          - {data_dir}/iatson_averages.csv        (Watson-NET output)
          - {data_dir}/triceratops/validation_scenarios.csv  (TRICERATOPS output)

        Writes:
          - {data_dir}/triceratops/bayesian_fpp.csv
            columns: nn_score, combined_fpp, combined_nfpp

        Does nothing if either input file is missing.

        :param data_dir: vetting output directory
        """
        iatson_file = data_dir + '/iatson_averages.csv'
        scenarios_file = data_dir + '/triceratops/validation_scenarios.csv'
        if not os.path.exists(iatson_file) or not os.path.exists(scenarios_file):
            return
        nn_score = pd.read_csv(iatson_file).loc[0, 'prediction_value_cal_mean']
        scenarios_df = pd.read_csv(scenarios_file)
        combined_fpp, combined_nfpp, _ = Watson._apply_bayesian_update(
            nn_score, scenarios_df)
        pd.DataFrame({
            'nn_score': [float(np.clip(nn_score, 1e-6, 1 - 1e-6))],
            'combined_fpp': [combined_fpp],
            'combined_nfpp': [combined_nfpp]
        }).to_csv(data_dir + '/triceratops/bayesian_fpp.csv', index=False)
        logging.info("Bayesian combined FPP: %.4f, NFPP: %.4f (nn_score=%.4f)",
                     combined_fpp, combined_nfpp, nn_score)

    @staticmethod
    def __start_in_process(function):
        """
        Runs the function in a forked process and returns it, to be joined. Where there is no fork the function runs
        here and now and None is returned, so the caller does the same in both cases.
        """
        if 'fork' not in multiprocessing.get_all_start_methods():
            function()
            return None
        process = multiprocessing.get_context('fork').Process(target=function)
        process.start()
        return process

    @staticmethod
    def __scenario_workers(scenarios, cpus, available_memory_gb=None, gb_per_scenario=2.0, max_workers=4):
        """
        How many scenarios are validated at the same time: at most one for every two cpus (each scenario uses a few
        threads for its simulations and does not scale beyond that), at most max_workers, and as many as the free
        memory holds (a scenario keeps its own copy of the target and its simulations, about 2 GB).
        """
        if available_memory_gb is None:
            try:
                with open("/proc/meminfo") as meminfo:
                    for line in meminfo:
                        if line.startswith("MemAvailable:"):
                            available_memory_gb = int(line.split()[1]) / 1024 / 1024
            except OSError:
                available_memory_gb = None
        workers = min(int(scenarios), max(1, int(cpus or 1) // 2), max_workers)
        if available_memory_gb is not None:
            workers = min(workers, max(1, int(available_memory_gb // gb_per_scenario)))
        return max(1, workers)

    @staticmethod
    def __validate_scenarios(inputs, cpus):
        """
        Validates the scenarios, at the same time in forked processes when there is room for it. They are independent
        realisations of the same validation, so the order of the results is the one of the inputs. Every process has
        to draw its own random numbers: a forked process inherits the state of the generator, and without a new
        seed every scenario would be the same one (the reason why this was run one after the other).
        """
        workers = Watson.__scenario_workers(len(inputs), cpus)
        if workers <= 1 or 'fork' not in multiprocessing.get_all_start_methods():
            return [TriceratopsThreadValidator.validate(scenario_input) for scenario_input in inputs]
        global _SCENARIO_INPUTS
        _SCENARIO_INPUTS = inputs
        threads = max(1, int(cpus or 1) // workers)
        logging.info("Validating %s scenarios, %s at the same time with %s threads each", len(inputs), workers, threads)
        try:
            with multiprocessing.get_context('fork').Pool(processes=workers, initializer=_one_blas_thread_per_worker) as pool:
                return pool.starmap(_validate_scenario_in_worker, [(index, threads) for index in range(len(inputs))],
                                    chunksize=1)
        finally:
            _SCENARIO_INPUTS = None

    @staticmethod
    def __fetch_trilegal_once(target):
        """
        Downloads the TRILEGAL stellar population of the TRICERATOPS target, once, before it is copied for every
        scenario. TRICERATOPS keeps the downloaded file in the target so that it does not ask the web service again,
        but every scenario works on its own copy: a copy made before the download has nothing kept and asks for the
        population again, one wait of the web service per scenario (a minute each). It is only a saving, so if
        anything goes wrong the scenarios ask for it themselves, as they always did.
        """
        try:
            if getattr(target, "trilegal_fname", 0) is None and getattr(target, "trilegal_url", None) is not None:
                logging.info("Downloading the TRILEGAL stellar population once for all the scenarios")
                target.trilegal_fname = trilegal_funcs.save_trilegal(target.trilegal_url, target.ID)
        except Exception:
            logging.exception("The TRILEGAL stellar population could not be downloaded in advance")
            target.trilegal_fname = None

    def execute_triceratops(self, cpus, indir, object_id, sectors, lc_file, transit_depth, period, t0,
                            transit_duration, rp_rstar, a_rstar, bins, scenarios, sigma_mode, contrast_curve_file,
                            additional_stars_file, transits_mask, star_file, ignore_ebs, resolved_companion,
                            ignore_background_stars, external_lc_files=None, filt_lcs=None):
        """ Calculates probabilities of the signal being caused by any of the following astrophysical sources:
        TP No unresolved companion. Transiting planet with Porb around target star. (i, Rp)
        EB No unresolved companion. Eclipsing binary with Porb around target star. (i, qshort)
        EBx2P No unresolved companion. Eclipsing binary with 2 × Porb around target star. (i, qshort)
        PTP Unresolved bound companion. Transiting planet with Porb around primary star. (i, Rp, qlong)
        PEB Unresolved bound companion. Eclipsing binary with Porb around primary star. (i, qshort, qlong)
        PEBx2P Unresolved bound companion. Eclipsing binary with 2 × Porb around primary star. (i, qshort, qlong)
        STP Unresolved bound companion. Transiting planet with Porb around secondary star. (i, Rp, qlong)
        SEB Unresolved bound companion. Eclipsing binary with Porb around secondary star. (i, qshort, qlong)
        SEBx2P Unresolved bound companion. Eclipsing binary with 2 × Porb around secondary star. (i, qshort, qlong)
        DTP Unresolved background star. Transiting planet with Porb around target star. (i, Rp, simulated star)
        DEB Unresolved background star. Eclipsing binary with Porb around target star. (i, qshort, simulated star)
        DEBx2P Unresolved background star. Eclipsing binary with 2 × Porb around target star. (i, qshort, simulated star)
        BTP Unresolved background star. Transiting planet with Porb around background star. (i, Rp, simulated star)
        BEB Unresolved background star. Eclipsing binary with Porb around background star. (i, qshort, simulated star)
        BEBx2P Unresolved background star. Eclipsing binary with 2 × Porb around background star. (i, qshort, simulated star)
        NTP No unresolved companion. Transiting planet with Porb around nearby star. (i, Rp)
        NEB No unresolved companion. Eclipsing binary with Porb around nearby star. (i, qshort)
        NEBx2P No unresolved companion. Eclipsing binary with 2 × Porb around nearby star. (i, qshort)
        FPP = 1 - (TP + PTP + DTP)
        NFPP = NTP + NEB + NEBx2P
        Giacalone & Dressing (2020) define validated planets as TOIs with NFPP < 10−3 and FPP < 0.015 (or FPP ≤ 0.01,
        when rounding to the nearest percent)

        :param cpus: number of cpus to be used
        :param indir: root directory to store the results
        :param id_int: the object id for which the analysis will be run
        :param sectors: the sectors of the tic
        :param lc_file: the light curve source file
        :param transit_depth: the depth of the transit signal (ppts)
        :param period: the period of the transit signal (days)
        :param t0: the t0 of the transit signal (days)
        :param transit_duration: the duration of the transit signal (minutes)
        :param rp_rstar: radius of planet divided by radius of star
        :param a_rstar: semimajor axis divided by radius of star
        :param bins: the number of bins to average the folded curve
        :param scenarios: the number of scenarios to validate
        :param sigma_mode: the way to calculate the sigma for the validation ['values_snr' | 'flux_err']
        :param contrast_curve_file: the auxiliary contrast curve file to give more information to the validation engine
        :param additional_stars_file: the additional stars to be appended to triceratops dataframe
        :param transits_mask: the mask of the transits
        :param star_df: the star dataframe containing the host parameters
        :param ignore_ebs: whether EB scenarios should be ignored
        :param resolved_companion: whether a resolved companion can be ensured or discarded
        :param ignore_background_stars: whether background star scenarios should be ignored
        :param external_lc_files: optional ground-based light-curve files for TRICERATOPS+
        :param filt_lcs: optional filters corresponding to external_lc_files
        :return str: the directory where the results are stored
        """
        save_dir = indir + "/triceratops"
        if os.path.exists(save_dir):
            shutil.rmtree(save_dir, ignore_errors=True)
        if not os.path.exists(save_dir):
            os.makedirs(save_dir)
        star_df = pd.read_csv(star_file)
        duration = transit_duration / 60 / 24
        logging.info("----------------------")
        logging.info("Validation procedures")
        logging.info("----------------------")
        logging.info("Pre-processing sectors")
        mission, mission_prefix, id_int = LcBuilder().parse_object_info(object_id)
        sectors = np.array(sectors)
        if mission == "TESS":
            sectors_cut = TesscutClass().get_sectors(objectname="TIC " + str(id_int))
            sectors_cut = np.array([sector_row["sector"] for sector_row in sectors_cut])
            if len(sectors) == 0:
                logging.warning("WARN: Sherlock sectors are empty, using TESSCUT sectors")
                sectors = sectors_cut
            else:
                if len(sectors) != len(sectors_cut):
                    logging.warning("WARN: Some sectors were not found in TESSCUT")
                    logging.warning("WARN: Sherlock sectors were: " + str(sectors))
                    logging.warning("WARN: TESSCUT sectors were: " + str(sectors_cut))
                sectors = np.intersect1d(sectors, sectors_cut)
            if len(sectors) == 0:
                logging.warning("There are no available sectors to be validated, skipping TRICERATOPS.")
                return save_dir, None, None
        logging.info("Will execute validation for sectors: " + str(sectors))
        lc = pd.read_csv(lc_file, header=0)
        time, flux, flux_err = lc["time"].values, lc["flux"].values, lc["flux_err"].values
        logging.info(f'lc file = {lc_file}')
        if np.all(time > 0): # assuming the light curve is not phased
            logging.info("Using phased light curve")
            for transit_mask in transits_mask:
                logging.info('* Transit mask with P=%.2f d, T0=%.2f d, Dur=%.2f min *', transit_mask["P"],
                             transit_mask["T0"], transit_mask["D"])
                time, flux, flux_err = LcbuilderHelper.mask_transits(time, flux,  transit_mask["P"],
                                                                     transit_mask["D"] / 60 / 24, transit_mask["T0"],
                                                                     flux_err)
        if contrast_curve_file is not None:
            logging.info("Reading contrast curve %s", contrast_curve_file)
            plt.clf()
            plt.close()
            cc = pd.read_csv(contrast_curve_file, header=None)
            sep, dmag = cc[0].values, cc[1].values
            plt.plot(sep, dmag, 'k-')
            plt.ylim(9, 0)
            plt.ylabel("$\\Delta K_s$", fontsize=20)
            plt.xlabel("separation ('')", fontsize=20)
            plt.savefig(save_dir + "/contrast_curve.png")
            plt.clf()
            plt.close()
            shutil.copy(contrast_curve_file, save_dir + "/cc_" + os.path.basename(contrast_curve_file))
        additional_stars_df = None
        if additional_stars_file is not None:
            logging.info("Reading additional stars file %s", additional_stars_file)
            additional_stars_df = pd.read_csv(additional_stars_file, index_col=False)
        logging.info("Preparing validation light curve for target")
        lc_len = len(time)
        zeros_lc = np.zeros(lc_len)
        depth = transit_depth / 1000
        if mission == "TESS":
            lc = TessLightCurve(time=time, flux=flux, flux_err=flux_err, quality=zeros_lc)
        else:
            lc = KeplerLightCurve(time=time, flux=flux, flux_err=flux_err, quality=zeros_lc)
        lc.extra_columns = []
        fig, axs = plt.subplots(1, 1, figsize=(8, 4), constrained_layout=True)
        if np.all(time > 0):  # assuming the light curve is not phased
            axs, bin_centers, bin_means, bin_stds, snr = \
                Watson.compute_phased_values_and_fill_plot(object_id, axs, lc, period, t0, depth, duration, rp_rstar,
                                                           a_rstar, bins=bins,
                                                           bin_err_mode=sigma_mode)

            bin_centers = (bin_centers - 0.5) * period
        else:
            flux_plot = lc.flux.value
            time_plot = lc.time.value
            bin_centers, bin_means, bin_width, bin_stds = LcbuilderHelper.bin(time_plot, flux_plot, bins,
                                                                              values_err=lc.flux_err.value,
                                                                              bin_err_mode=sigma_mode)
            axs.scatter(time_plot, flux_plot, 2, color="blue", alpha=0.1)
            if bins is not None and len(flux_plot) > bins:
                axs.errorbar(bin_centers, bin_means, yerr=bin_stds / 2, xerr=bin_width / 2, marker='o', markersize=2,
                             color='darkorange', alpha=1, linestyle='none')
            axs.set_xlabel("Time (d)")
            axs.set_ylabel("Flux norm.")
            if len(flux_plot) > 0 and np.any(~np.isnan(flux_plot)):
                axs.set_ylim(np.nanmin(flux_plot), np.nanmax(flux_plot))
        plt.savefig(save_dir + "/folded_curve.png")
        plt.clf()
        plt.close()
        logging.info("Sigma mode is %s", sigma_mode)
        sigma = np.nanmean(bin_stds)
        logging.info("Flux err (ppm) = %s", sigma * 1000000)
        logging.info("Acquiring triceratops target")
        target = tr.target(ID=id_int, mission=mission, sectors=sectors)
        if additional_stars_df is not None:
            for row_index, row in additional_stars_df.iterrows():
                target_id = row['obj_id'].removeprefix('TIC ')
                if len(target.stars.loc[target.stars['ID'] == target_id]) == 0:
                    logging.info("Appending star with id %s", row['obj_id'])
                    target.add_star(row['obj_id'], row['tess_mag'], row['bound'])
                else:
                    logging.info("Overwriting star with id %s", row['obj_id'])
                if row['tess_mag'] != None and not np.isnan(row['tess_mag']):
                    target.stars.loc[target.stars['ID'] == target_id, 'Tmag'] = row['tess_mag']
                if row['j'] != None and not np.isnan(row['j']):
                    target.stars.loc[target.stars['ID'] == target_id, 'Jmag'] = row['j']
                if row['h'] != None and not np.isnan(row['h']):
                    target.stars.loc[target.stars['ID'] == target_id, 'Hmag'] = row['h']
                if row['k'] != None and not np.isnan(row['k']):
                    target.stars.loc[target.stars['ID'] == target_id, 'Kmag'] = row['k']
                if row['ra'] != None and not np.isnan(row['ra']):
                    target.stars.loc[target.stars['ID'] == target_id, 'ra'] = row['ra']
                if row['dec'] != None and not np.isnan(row['dec']):
                    target.stars.loc[target.stars['ID'] == target_id, 'dec'] = row['dec']
                if row['M_star'] != None and not np.isnan(row['M_star']):
                    target.stars.loc[target.stars['ID'] == target_id, 'mass'] = row['M_star']
                if row['R_star'] != None and not np.isnan(row['R_star']):
                    target.stars.loc[target.stars['ID'] == target_id, 'rad'] = row['R_star']
                if row['Teff_star'] != None and not np.isnan(row['Teff_star']):
                    target.stars.loc[target.stars['ID'] == target_id, 'Teff'] = row['Teff_star']
                if row['sep_arsec'] != None and not np.isnan(row['sep_arsec']):
                    target.stars.loc[target.stars['ID'] == target_id, 'sep (arcsec)'] = row['sep_arsec']
                if row['PA'] != None and not np.isnan(row['PA']):
                    target.stars.loc[target.stars['ID'] == target_id, 'PA (E of N)'] = row['PA']
        # TODO allow user input apertures
        logging.info("Reading apertures from directory")
        with open(self.object_dir + "/apertures.yaml") as f:
            apertures = yaml.load(f, yaml.SafeLoader)
        apertures = apertures["sectors"]
        valid_apertures = {}
        for sector, aperture in apertures.items():
            if sector in sectors:
                aperture = Watson.get_aperture_for_sector(apertures, sector)
                valid_apertures[sector] = aperture
                target.plot_field(save=True, fname=save_dir + "/field_S" + str(sector), sector=sector,
                                  ap_pixels=aperture)
        valid_apertures = np.array([aperture for sector, aperture in valid_apertures.items() if len(aperture) > 0], dtype=object)
        logging.info("Calculating validation closest stars depths")
        target.calc_depths(depth, valid_apertures)
        target.stars.to_csv(save_dir + "/stars.csv", index=False)
        if np.isnan(target.stars.loc[0, 'mass']):
            target.stars.loc[0, 'mass'] = star_df['M_star']
        if np.isnan(target.stars.loc[0, 'rad']):
            target.stars.loc[0, 'rad'] = star_df['R_star']
        if np.isnan(target.stars.loc[0, 'Teff']):
            target.stars.loc[0, 'Teff'] = star_df['Teff']
        bound_stars = additional_stars_df.loc[additional_stars_df['bound'] == True, 'obj_id'].tolist() if additional_stars_df is not None else []
        Watson.__fetch_trilegal_once(target)
        logging.info("Preparing validation processes inputs")
        input_n_times = [ValidatorInput(save_dir, copy.deepcopy(target), bin_centers, bin_means, sigma, period, depth,
                                        valid_apertures, value, contrast_curve_file, ignore_ebs=ignore_ebs,
                                        resolved_companion=resolved_companion,
                                        ignore_background_stars=ignore_background_stars,
                                        bound_stars=bound_stars,
                                        external_lc_files=external_lc_files,
                                        filt_lcs=filt_lcs)
                         for value in range(0, scenarios)]
        logging.info("Start validation processes")
        validation_results = Watson.__validate_scenarios(input_n_times, cpus)
        logging.info("Finished validation processes")
        fpp_sum = 0
        fpp2_sum = 0
        fpp3_sum = 0
        fpp_system_sum = 0
        fpp2_system_sum = 0
        fpp3_system_sum = 0
        nfpp_sum = 0
        probs_total_df = None
        scenarios_num = len(validation_results[0][7])
        star_num = np.zeros((len(validation_results), scenarios_num))
        u1 = np.zeros((len(validation_results), scenarios_num))
        u2 = np.zeros((len(validation_results), scenarios_num))
        fluxratio_EB = np.zeros((len(validation_results), scenarios_num))
        fluxratio_comp = np.zeros((len(validation_results), scenarios_num))
        target = input_n_times[0].target
        target.star_num = np.zeros(scenarios_num)
        target.u1 = np.zeros(scenarios_num)
        target.u2 = np.zeros(scenarios_num)
        target.fluxratio_EB = np.zeros(scenarios_num)
        target.fluxratio_comp = np.zeros(scenarios_num)
        logging.info("Computing final probabilities from the %s scenarios", scenarios)
        fpps = [validation_result[0] for validation_result in validation_results]
        fpps_system = [validation_result[4] for validation_result in validation_results]
        nfpps = [validation_result[1] for validation_result in validation_results]
        fpp_err = np.std(fpps)
        fpp_system_err = np.std(fpps_system)
        nfpp_err = np.std(nfpps)
        i = 0
        with open(save_dir + "/validation.csv", 'w') as the_file:
            the_file.write("scenario,FPP,FPP2,FPP3+,FPP_sys,FPP2_sys,FPP3+_sys,NFPP\n")
            for fpp, nfpp, fpp2, fpp3, fpp_system, fpp2_system, fpp3_system, probs_df, star_num_arr, u1_arr, u2_arr, fluxratio_EB_arr, fluxratio_comp_arr \
                    in validation_results:
                if probs_total_df is None:
                    probs_total_df = probs_df
                else:
                    probs_total_df = pd.concat((probs_total_df, probs_df))
                fpp_sum = fpp_sum + fpp
                fpp2_sum = fpp2_sum + fpp2
                fpp3_sum = fpp3_sum + fpp3
                fpp_system_sum = fpp_system_sum + fpp_system
                fpp2_system_sum = fpp2_system_sum + fpp2_system
                fpp3_system_sum = fpp3_system_sum + fpp3_system
                nfpp_sum = nfpp_sum + nfpp
                star_num[i] = star_num_arr
                u1[i] = u1_arr
                u2[i] = u2_arr
                fluxratio_EB[i] = fluxratio_EB_arr
                fluxratio_comp[i] = fluxratio_comp_arr
                the_file.write(str(i) + "," + str(fpp) + "," + str(fpp2) + "," + str(fpp3) + "," + str(fpp_system) +
                               "," + str(fpp2_system) + "," + str(fpp3_system) + "," + str(nfpp) + "\n")
                i = i + 1
            for i in range(0, scenarios_num):
                target.u1[i] = np.mean(u1[:, i])
                target.u2[i] = np.mean(u2[:, i])
                target.fluxratio_EB[i] = np.mean(fluxratio_EB[:, i])
                target.fluxratio_comp[i] = np.mean(fluxratio_comp[:, i])
            fpp_sum = fpp_sum / scenarios
            fpp2_sum = fpp2_sum / scenarios
            fpp3_sum = fpp3_sum / scenarios
            fpp_system_sum = fpp_system_sum / scenarios
            fpp2_system_sum = fpp2_system_sum / scenarios
            fpp3_system_sum = fpp3_system_sum / scenarios
            nfpp_sum = nfpp_sum / scenarios
            the_file.write("MEAN" + "," + str(fpp_sum) + "," + str(fpp2_sum) + "," +
                           str(fpp3_sum) + "," + str(fpp_system_sum) + "," + str(fpp2_system_sum) +
                           "," + str(fpp3_system_sum) + "," + str(nfpp_sum))
        logging.info("Plotting mean scenario outputs")
        if fpp_sum != fpp_system_sum:
            Watson.plot_triceratops_output([fpp_sum, fpp_system_sum], [nfpp_sum] * 2,
                                              [fpp_err, fpp_system_err], [nfpp_err] * 2, save_dir,
                                              labels=['FPP', 'FPP_system'])
        else:
            Watson.plot_triceratops_output([fpp_sum], [nfpp_sum],
                                              [fpp_err], [nfpp_err], save_dir)
        probs_total_df = probs_total_df.groupby(["ID", "scenario"], as_index=False).mean()
        target.probs = probs_total_df
        probs_total_df["scenario"] = pd.Categorical(probs_total_df["scenario"], ["TP", "EB", "EBx2P", "PTP", "PEB",
                                                                                 "PEBx2P", "STP", "SEB", "SEBx2P",
                                                                                 "DTP", "DEB", "DEBx2P", "BTP", "BEB",
                                                                                 "BEBx2P", "NTP", "NEB", "NEBx2P"])
        probs_total_df = probs_total_df.sort_values("scenario")
        probs_total_df.to_csv(save_dir + "/validation_scenarios.csv", index=False)
        logging.info("---------------------------------")
        logging.info("Final probabilities computed")
        logging.info("---------------------------------")
        logging.info("FPP=%s", fpp_sum)
        logging.info("FPP2(Lissauer et al, 2012)=%s", fpp2_sum)
        logging.info("FPP3+(Lissauer et al, 2012)=%s", fpp3_sum)
        logging.info("FPP_system=%s", fpp_system_sum)
        logging.info("FPP2_system(Lissauer et al, 2012)=%s", fpp2_system_sum)
        logging.info("FPP3+_system(Lissauer et al, 2012)=%s", fpp3_system_sum)
        logging.info("NFPP=%s", nfpp_sum)
        return save_dir

    @staticmethod
    def plot_triceratops_output(fpps, nfpps, fpp_errs, nfpp_errs, target_dir, labels=None, legend_position='upper right'):
        """
        Given the TRICERATOPS informed FPP and NFPP, creates a plot with the information and the FP and Likely Planet
        thresholds

        :param fpp: the False Positive Probability
        :param nfpp: the Nearby False Positive Probability
        :param fpp_err: the False Positive Probability Error
        :param nfpp_err: the Nearby False Positive Probability Error
        :param target_dir: directory to store the plot
        """
        min_fpp = 0.000001
        likely = (0.5, 0.001)
        likely_nfpp = 0.1
        fig, axs = plt.subplots(1, 1, figsize=(8, 8), constrained_layout=True)
        for index, fpp in enumerate(fpps):
            nfpp = nfpps[index] if nfpps[index] > min_fpp else min_fpp
            fpp = fpp if fpp > min_fpp else min_fpp
            axs.errorbar(fpp, nfpp, xerr=fpp_errs[index], yerr=nfpp_errs[index], marker="o", markersize=15,
                         label=labels[index] if labels is not None else None)
        #axs.set_xlim([0, 1])
        #axs.set_ylim([0, 1])
        axs.set_yscale('log', base=10)
        #axs.set_yscale('log', base=10)
        axs.set_title("FPP / NFPP Map", fontsize=25)
        axs.set_xlabel('FPP', fontsize=25)
        axs.set_ylabel('NFPP', fontsize=25)
        axs.axhspan(0, likely[1], 0, likely[0], color="lightgreen", label="Likely Planet")
        axs.axhspan(likely_nfpp, 1, color="gainsboro", label="Likely NFP")
        axs.plot(min_fpp, min_fpp, markersize=0)
        if labels is not None:
            axs.legend(loc=legend_position, fontsize=20)
        axs.text(0.77, 0.115, "Likely NFP", fontsize=20)
        axs.text(0.23, 0.00057, "Likely Planet", fontsize=20)
        axs.tick_params(axis='both', which='major', labelsize=15)
        axs.set_xlim([0, 1])
        fig.savefig(target_dir + "/triceratops_map.png")
        fig.clf()
        plt.close()

    @staticmethod
    def probs_without_scenarios(csv_file, no_scenarios):
        """
        Helper method to re-compute the probabilities removing the given scenarios

        :param csv_file: the csv file with all the scenarios probabilities
        :param no_scenarios: the scenarios to be removed from the calculation of probabilities
        :return: the new fpp, nfpp, fpp2, fpp3 and the filtered scenarios dataframe
        """
        scenarios_df = pd.read_csv(csv_file)
        scenarios_prob = scenarios_df['prob'].sum()
        filtered_scenarios_df = scenarios_df.loc[~scenarios_df['scenario'].isin(no_scenarios)]
        filtered_prob = filtered_scenarios_df['prob'].sum()
        filtered_scenarios_df['prob'] = filtered_scenarios_df['prob'] * scenarios_prob / filtered_prob
        filtered_prob_sum = filtered_scenarios_df['prob'].sum()
        filtered_scenarios_df['prob'] = filtered_scenarios_df['prob'] / filtered_prob_sum
        fpp = 1 - filtered_scenarios_df[filtered_scenarios_df['scenario'].isin(['TP', 'PTP', 'DTP'])]['prob'].sum()
        fpp2 = 1 - 25 * (1 - fpp) / (25 * (1 - fpp) + fpp)
        fpp3 = 1 - 50 * (1 - fpp) / (50 * (1 - fpp) + fpp)
        nfpp = filtered_scenarios_df[filtered_scenarios_df['scenario'].isin(['NTP', 'NEB', 'NEBx2P'])]['prob'].sum()
        print("Filtered scenarios " + str(no_scenarios) + " for file " + csv_file)
        print("FPP: " + str(fpp) + "   FPP2: " + str(fpp2) + "   FPP3+: " + str(fpp3) + "   NFPP: " + str(nfpp))
        return fpp, nfpp, fpp2, fpp3, filtered_scenarios_df

    def __landscape_report(self, id, ra, dec, t0, period, duration, depth, transits_list, v, j, h, k, lc_file,
                           lc_data_file, tpfs_dir, apertures_file, star_file, transits_mask):
        """Builds the compact landscape report. A convenience output: it never raises.

        :return: True when the PDF was written, False when the caller should fall back to the legacy report
        """
        try:
            from watson.landscape_report import ReportInputs, write_landscape_report
            inputs = ReportInputs(self.data_dir, id, ra, dec, t0, period, duration, depth, v, j, h, k, lc_file,
                                  lc_data_file, tpfs_dir, apertures_file, star_file, transits_list, transits_mask)
            pages = write_landscape_report(inputs, f"{self.data_dir}/{id}_transits_validation_report.pdf")
            logging.info("Landscape vetting report written with %s pages", pages)
            return True
        except (Exception, SystemExit):
            logging.exception("The landscape vetting report failed, falling back to the legacy report")
            return False

    def report(self, id, ra, dec, t0, period, duration, depth, transits_list, summary_list_t0s_indexes, v, j, h, k,
               with_tpfs=True, only_summary=False):
        """Generate vetting validation PDF reports.

        Parameters
        ----------
        id : str
            Target identifier.
        ra : float
            Right ascension in degrees.
        dec : float
            Declination in degrees.
        t0 : float
            Mid-transit epoch.
        period : float
            Orbital period in days.
        duration : float
            Transit duration.
        depth : float
            Transit depth.
        transits_list : list
            List of individual transit data.
        summary_list_t0s_indexes : list
            Summary transit indices to highlight.
        v : float or None
            V-band magnitude.
        j : float or None
            J-band magnitude.
        h : float or None
            H-band magnitude.
        k : float or None
            K-band magnitude.
        with_tpfs : bool
            Whether to include TPF-based plots.
        only_summary : bool
            If True, generate only the summary report.
        """
        if not only_summary:
            file_name = "transits_validation_report.pdf"
            logging.info("Creating complete report")
            report = Report(self.data_dir, file_name, id, ra, dec, t0, period, duration, depth, transits_list, None,
                            v, j, h, k, with_tpfs)
            report.create_report()
        file_name = "transits_validation_report_summary.pdf"
        logging.info("Creating summary report")
        report = Report(self.data_dir, file_name, id, ra, dec, t0, period, duration, depth, transits_list,
                        summary_list_t0s_indexes, v, j, h, k, with_tpfs, is_summary=True)
        report.create_report()


    def vetting_with_data(self, candidate_df, star, transits_df, cpus, create_fov_plots=False, cadence_fov=None,
                          transits_mask=None, iatson_enabled=False, iatson_inputs_save=False, gpt_enabled=False,
                          gpt_api_key=None, only_summary=False, bootstrap_scenarios=100, triceratops_bins=100,
                          triceratops_scenarios=5, triceratops_curve_file=None,
                          triceratops_contrast_curve_file=None,
                           triceratops_additional_stars_file=None, triceratops_sigma_mode='values_snr',
                           triceratops_ignore_ebs=False, triceratops_resolved_companion=None,
                           triceratops_ignore_background_stars=False, sectors=None,
                           main_fit_dir=None, odd_fit_dir=None, even_fit_dir=None,
                           triceratops_external_lc_files=None, triceratops_filt_lcs=None, legacy_report=False,
                           dv_stats_mode='watson'):
        """
        Same than vetting but receiving a candidate dataframe and a star dataframe with one row each.
        :param candidate_df: the candidate dataframe containing id, period, t0, transits and sectors data.
        :param star: the star dataframe with the star info.
        :param transits_df: a dataframe containing the transits information with columns 't0', 'depth' and 'depth_err'
        :param cpus: the number of cpus to be used.
        :param create_fov_plots: whether to generate Field Of View plots.
        :param cadence_fov: the cadence to use to download fov_plots
        :param transits_mask: array with shape [{P:period, T0:t0, D:d}, ...] to use for transits masking before vetting
        :param iatson_enabled: whether the cross validation deep learning model should be run
        :param iatson_inputs_save: whether the iatson input values plots should be stored
        :param gpt_enabled: whether gpt analysis should be done
        :param gpt_api_key: gpt api key
        :param only_summary: whether only summary report should be created
        :param main_fit_dir: directory containing allesfitter results for the main fit (all transits)
        :param odd_fit_dir: directory containing allesfitter results for odd transits only
        :param even_fit_dir: directory containing allesfitter results for even transits only
        :param dv_stats_mode: 'watson' or 'kepler', see ``vetting``
        """
        if transits_mask is None:
            transits_mask = []
        df = candidate_df.iloc[0]
        # TODO get the transit time list
        id = df['id']
        period = df['period']
        t0 = df['t0']
        rp_rstar = df['rp_rs']
        a_rstar = df['a'] / star["R_star"] * constants.AU_TO_RSUN
        duration = df['duration']
        depth = df['depth']
        depth_err = df['depth_err']
        run = int(df['number'])
        curve = int(df['curve'])
        sectors = df['sectors'] if sectors is None else sectors
        if isinstance(sectors, (int, np.integer)):
            sectors = [sectors]
        elif isinstance(sectors, (str)):
            sectors = sectors.split(',')
            sectors = [int(x) for x in sectors]
        lc_file = "/lc_" + str(curve) + ".csv"
        lc_file = self.object_dir + lc_file
        lc_data_file = self.object_dir + "/lc_data.csv"
        star_file = self.object_dir + '/params_star.csv'
        tpfs_dir = self.object_dir + "/tpfs"
        apertures_file = self.object_dir + "/apertures.yaml"
        try:
            self.vetting(id, period, t0, duration, depth, depth_err, sectors, rp_rstar=rp_rstar, a_rstar=a_rstar, cpus=cpus,
                         lc_file=lc_file, lc_data_file=lc_data_file, tpfs_dir=tpfs_dir, apertures_file=apertures_file,
                         create_fov_plots=create_fov_plots, cadence_fov=cadence_fov, ra=star["ra"],
                         dec=star["dec"], transits_list=None if transits_df is None else transits_df.to_dict("list"),
                         transits_mask=transits_mask, star_file=star_file, iatson_enabled=iatson_enabled,
                         iatson_inputs_save=iatson_inputs_save, gpt_enabled=gpt_enabled, gpt_api_key=gpt_api_key,
                         only_summary=only_summary,  bootstrap_scenarios=bootstrap_scenarios,
                         triceratops_bins=triceratops_bins, triceratops_scenarios=triceratops_scenarios,
                         triceratops_contrast_curve_file=triceratops_contrast_curve_file,
                         triceratops_curve_file=triceratops_curve_file,
                         triceratops_additional_stars_file=triceratops_additional_stars_file,
                         triceratops_sigma_mode=triceratops_sigma_mode,
                         triceratops_ignore_ebs=triceratops_ignore_ebs,
                          triceratops_resolved_companion=triceratops_resolved_companion,
                          triceratops_ignore_background_stars=triceratops_ignore_background_stars,
                          triceratops_external_lc_files=triceratops_external_lc_files,
                          triceratops_filt_lcs=triceratops_filt_lcs,
                          main_fit_dir=main_fit_dir, odd_fit_dir=odd_fit_dir, even_fit_dir=even_fit_dir,
                          legacy_report=legacy_report, dv_stats_mode=dv_stats_mode)
        except Exception as e:
            traceback.print_exc()

    def __process(self, id, period, t0, duration, depth, depth_err, rp_rstar, a_rstar, cpus, lc_file, lc_data_file, tpfs_dir,
                  apertures_file, create_fov_plots=False, cadence_fov=None, ra_fov=None, dec_fov=None,
                  transits_list=None, transits_mask=None, sectors=None, star_file=None, iatson_enabled=False,
                  iatson_inputs_save=False, gpt_enabled=False, gpt_api_key=None, only_summary=False,
                  bootstrap_scenarios=100, main_fit_dir=None, odd_fit_dir=None, even_fit_dir=None,
                  legacy_report=True, dv_stats_mode='watson'):
        """
        Performs the analysis to generate PNGs and Transits Validation Report.
        :param id: the target star id
        :param period: the period of the candidate in days
        :param t0: the epoch in days
        :param duration: the duration of the transit of the candidate in minutes
        :param depth: the depth of the transit of the candidate in ppts
        :param sectors: sectors/quarters/campaigns to be used
        :param rp_rstar: Rp / Rstar
        :param a_rstar: Semi-major axis / Rstar
        :param cpus: number of cpus to be used
        :param lc_file: the file containing the curve
        :param lc_data_file: the file containing the raw curve and the motion, centroids and quality flags
        :param tpfs_dir: the directory containing the tpf files
        :param apertures_file: the file containing the apertures
        :param create_fov_plots: whether to create FOV plots
        :param cadence_fov: the cadence to use to download fov_plots
        :param ra_fov: the RA to use to download fov_plots
        :param dec_fov: the DEC to use to download fov_plots
        :param transits_list: a list of dictionaries with shape: {'t0': value, 'depth': value, 'depth_err': value}
        :param transits_mask: array with shape [{P:period, T0:t0, D:d}, ...] to use for transits masking before vetting
        :param star_file: the file containing the star info
        :param iatson_enabled: whether the cross validation deep learning model should be run
        :param iatson_inputs_save: whether the iatson input values plots should be stored
        :param gpt_enabled: whether gpt analysis should be done
        :param gpt_api_key: gpt api key
        :param only_summary: whether only the summary report should be created
        :param bootstrap_scenarios: number of bootstrap scenarios
        :param main_fit_dir: directory containing allesfitter results for the main fit (all transits)
        :param odd_fit_dir: directory containing allesfitter results for odd transits only
        :param even_fit_dir: directory containing allesfitter results for even transits only
        :param dv_stats_mode: 'watson' or 'kepler', see ``vetting``
        """
        logging.info("Running Transit Plots")
        lc, lc_data, lc_data_norm, tpfs = Watson.initialize_lc_and_tpfs(id, lc_file, lc_data_file, tpfs_dir,
                                                          transits_mask=transits_mask)
        star_df = pd.read_csv(star_file)
        apertures = None
        if os.path.exists(apertures_file):
            with open(apertures_file) as apertures_io:
                apertures = yaml.load(apertures_io, yaml.SafeLoader)
            apertures = apertures["sectors"]
            if sectors is None:
                sectors = [sector for sector in apertures.keys()]
            mission, mission_prefix, mission_int_id = LcBuilder().parse_object_info(id)
            if create_fov_plots:
                if cadence_fov is None:
                    cadence_fov = LcbuilderHelper.compute_cadence(lc.time.value)
                Watson.vetting_field_of_view(self.data_dir, mission, mission_int_id, cadence_fov, ra_fov, dec_fov,
                                             list(apertures.keys()), "tpf", apertures, cpus)
        summary_t0s_indexes = None
        if transits_list is not None:
            transits_list_not_nan_indexes = \
                Watson.plot_transits_statistics(self.data_dir, id, t0, period, transits_list)
            transit_t0s_list = np.array(transits_list["t0"])[transits_list_not_nan_indexes]
            transit_depths = np.array(transits_list["depth"])[transits_list_not_nan_indexes]
            summary_t0s_indexes = np.argwhere((transit_depths == np.max(transit_depths)) |
                                              (transit_depths == np.min(transit_depths))).flatten()
            if len(transit_depths) > 2:
                closest_depths_to_mean = np.abs(transit_depths - depth)
                summary_t0s_indexes = np.append(summary_t0s_indexes, np.argmin(closest_depths_to_mean))
        else:
            transit_t0s_list = LcbuilderHelper.compute_t0s(lc.time.value, period, t0, duration / 60 / 24)
        mission, mission_prefix, target_id = MissionDataPreparer.parse_object_id(id)
        metrics_df = pd.DataFrame(columns=['metric', 'score', 'passed'])
        habitability_calculator = HabitabilityCalculator()
        duration_to_period = duration / 60 / 24 / period
        lc_df = pd.DataFrame(columns=['time', 'flux', 'flux_err', 'time_folded', 'time_folded_sec'])
        lc_df['time'] = lc.time.value
        lc_df['flux'] = lc.flux.value
        lc_df['flux_err'] = lc.flux_err.value
        lc_df['time_folded'] = foldedleastsquares.fold(lc_df['time'].to_numpy(), period, t0 + period / 2)
        lc_df['time_folded_sec'] = foldedleastsquares.fold(lc_df['time'].to_numpy(), period, t0)
        lc_df_it = lc_df[(lc_df['time_folded'] > 0.5 - duration_to_period / 2) & (
                    lc_df['time_folded'] < 0.5 + duration_to_period / 2)]
        lc_df_it = lc_df_it.sort_values(by=['time_folded'])
        lc_df_secit = lc_df[(lc_df['time_folded_sec'] > 0.5 - duration_to_period / 2) & (
                    lc_df['time_folded_sec'] < 0.5 + duration_to_period / 2)]
        lc_df_secit = lc_df_secit.sort_values(by=['time_folded_sec'])
        sec_depth = 1 - lc_df_secit['flux'].dropna().median()
        # error of the median of the points in the secondary eclipse
        sec_depth_err = np.sqrt(np.pi / 2) * lc_df_secit['flux'].dropna().std() / np.sqrt(max(1, lc_df_secit['flux'].count()))
        sec_depth_ppt = None
        sec_depth_err_ppt = None
        odd_depth_ppt = None
        odd_depth_err_ppt = None
        even_depth_ppt = None
        even_depth_err_ppt = None
        if main_fit_dir is not None:
            try:
                sec_depth_ppt, sec_depth_err_ppt = Watson._extract_allesfitter_occultation_depth(main_fit_dir)
                sec_depth = sec_depth_ppt / 1000
                sec_depth_err = sec_depth_err_ppt / 1000
            except (FileNotFoundError, IndexError, KeyError) as e:
                logging.info("Could not load occultation depth from allesfitter, using LC estimate: %s", e)
        if odd_fit_dir is not None and even_fit_dir is not None:
            try:
                odd_depth_ppt, odd_depth_err_ppt = Watson._extract_allesfitter_depth(odd_fit_dir)
                even_depth_ppt, even_depth_err_ppt = Watson._extract_allesfitter_depth(even_fit_dir)
            except (FileNotFoundError, IndexError, KeyError) as e:
                logging.info("Could not load odd/even depths from allesfitter: %s", e)
        primary_depth = depth / 1000
        primary_depth_err = depth_err / 1000
        if sec_depth <= 0:
            sec_depth = 1e-6
        rad_p = (ufloat(primary_depth, primary_depth_err) * (ufloat(star_df.iloc[0]['R_star'], np.nanmax(
            [star_df.iloc[0]['R_star_uerr'], star_df.iloc[0]['R_star_lerr']])) ** 2)) ** 0.5
        # solar radii, the unit of calculate_albedo
        rp = rad_p.n
        rp_err = rad_p.s
        # obj_id, ra, dec, R_star, R_star_lerr, R_star_uerr, M_star, M_star_lerr, M_star_uerr, Teff_star,
        # Teff_star_lerr, Teff_star_uerr, ld_a, ld_b, logg, logg_err, feh, feh_err, v, v_err, j, j_err, k, k_err, h,
        # h_err, kp
        planet_eq_temp, planet_eq_temp_low_err, planet_eq_temp_up_err = (
            habitability_calculator.calculate_teq(star_df.iloc[0]['M_star'], star_df.iloc[0]['M_star_lerr'],
                                                  star_df.iloc[0]['M_star_uerr'],
                                                  star_df.iloc[0]['R_star'], star_df.iloc[0]['R_star_lerr'],
                                                  star_df.iloc[0]['R_star_uerr'],
                                                  period, 0.0001, 0.0001,
                                                  star_df.iloc[0]['Teff_star'], star_df.iloc[0]['Teff_star_lerr'],
                                                  star_df.iloc[0]['Teff_star_uerr'],
                                                  albedo=0.3))
        planet_eff_temp, planet_eff_temp_low_err, planet_eff_temp_up_err = (
            habitability_calculator.calculate_teff(star_df.iloc[0]['Teff_star'], star_df.iloc[0]['Teff_star_lerr'],
                                                   star_df.iloc[0]['Teff_star_uerr'],
                                                   sec_depth, sec_depth_err, sec_depth_err, primary_depth, primary_depth_err,
                                                   primary_depth_err))
        albedo, albedo_low_err, albedo_up_err = (
            habitability_calculator.calculate_albedo(sec_depth, sec_depth_err, sec_depth_err,
                                                     period, 0.0001, 0.0001,
                                                     star_df.iloc[0]['M_star'], star_df.iloc[0]['M_star_lerr'],
                                                     star_df.iloc[0]['M_star_uerr'],
                                                     rp, rp_err, rp_err))
        temp_stat = habitability_calculator.calculate_planet_temperature_stat(
            planet_eq_temp, planet_eq_temp_low_err, planet_eq_temp_up_err,
            planet_eff_temp, planet_eff_temp_low_err, planet_eff_temp_up_err
        )
        albedo_stat = habitability_calculator.calculate_albedo_stat(albedo, albedo_low_err, albedo_up_err)
        # (1 - albedo) / error: it fails only when the albedo is significantly above 1, more than a planet can reflect
        albedo_passed = int(albedo_stat >= -3)
        kepler_stats = Watson.compute_kepler_dv_stats(self.data_dir, id, lc_file, period, t0, duration, depth, star_df,
                                                      transits_mask, cpus) if dv_stats_mode == 'kepler' else None
        if kepler_stats is not None:
            # NaN when DR25 would have no value (no star or no secondary): WATSON-NET reads it as 0, as in its training
            temp_stat, albedo_stat = kepler_stats['temp_stat'], kepler_stats['albedo_stat']
            albedo_passed = int(not albedo_stat > 3)
        metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
            {'metric': ['temp_stat'], 'score': [temp_stat], 'passed': [int(not temp_stat > 3)]}, orient='columns')], ignore_index=True)
        metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
            {'metric': ['albedo_stat'], 'score': [albedo_stat], 'passed': [albedo_passed]}, orient='columns')], ignore_index=True)
        snrs = Watson.plot_all_folded_cadences(self.data_dir, mission_prefix, mission, target_id, lc, sectors, period,
                                               t0, duration, primary_depth, rp_rstar, a_rstar, transits_mask, cpus)
        if len(snrs.values()) > 0:
            for cadence, snr in snrs.items():
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': [cadence + '_snr'], 'score': [snr], 'passed': [int(snr > 3)]},
                    orient='columns')], ignore_index=True)
        snr_p_t0, secondary_snr, odd_even_correlation = \
            self.plot_folded_curve(self.data_dir, id, lc, period, t0, duration, primary_depth, rp_rstar, a_rstar,
                                   sec_depth=sec_depth_ppt, sec_depth_err=sec_depth_err_ppt,
                                   odd_depth=odd_depth_ppt, even_depth=even_depth_ppt)
        metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
            {'metric': ['snr'], 'score': [snr_p_t0], 'passed': [int(snr_p_t0 > 3)]}, orient='columns')], ignore_index=True)
        metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
            {'metric': ['secondary_snr'], 'score': [secondary_snr], 'passed': [int(secondary_snr < 3)]}, orient='columns')], ignore_index=True)
        if odd_depth_ppt is not None and even_depth_ppt is not None:
            odd_even_depth_diff = abs(odd_depth_ppt - even_depth_ppt)
            odd_even_depth_sigma = odd_even_depth_diff / np.sqrt(odd_depth_err_ppt ** 2 + even_depth_err_ppt ** 2)
            metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                {'metric': ['odd_even_depth_diff'], 'score': [odd_even_depth_diff],
                 'passed': [np.nan]}, orient='columns')], ignore_index=True)
            metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                {'metric': ['odd_even_depth_sigma'], 'score': [odd_even_depth_sigma],
                 'passed': [0 if odd_even_depth_sigma > 3 else (np.nan if odd_even_depth_sigma >= 1 else 1)]},
                orient='columns')], ignore_index=True)
            Watson._plot_odd_even_comparison(self.data_dir, main_fit_dir or odd_fit_dir, odd_fit_dir, even_fit_dir)
        else:
            metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                {'metric': ['odd_even_correlation'], 'score': [odd_even_correlation],
                 'passed': [1 if odd_even_correlation > 0.9 else (0 if odd_even_correlation < 0.8 else np.nan)]},
                orient='columns')], ignore_index=True)
        if ra_fov is not None and dec_fov is not None:
            if tpfs is not None and len(tpfs) > 0:
                offset_ra, offset_dec, offset_err, distance_sub_arcs, core_flux_snr, halo_flux_snr, og_score, \
                centroids_ra_snr, centroids_dec_snr =\
                    Watson.plot_folded_tpfs(self.data_dir, mission_prefix, mission, target_id, ra_fov, dec_fov, lc, lc_data,
                                        tpfs, lc_file, lc_data_file, tpfs_dir, sectors, period, t0, duration, primary_depth,
                                        rp_rstar, a_rstar, transits_mask, transit_t0s_list, apertures, cpus)
                pixel_size = LcbuilderHelper.mission_pixel_size(mission)
                pixel_size_degrees = pixel_size / 3600
                offset_test = np.sqrt((offset_ra - ra_fov) ** 2 + (offset_dec - dec_fov) ** 2) < pixel_size / 3600
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['transit_offset_ra'], 'score': [offset_ra], 'passed': [np.nan]}, orient='columns')],
                                       ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['transit_offset_dec'], 'score': [offset_dec], 'passed': [np.nan]}, orient='columns')], ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['transit_offset_err'], 'score': [offset_err], 'passed': [1 if offset_err < pixel_size * 3 / 3600 else np.nan]}, orient='columns')], ignore_index=True)
                target_dist = np.sqrt(((offset_ra - ra_fov) * np.cos(np.radians(dec_fov))) ** 2 + (offset_dec - dec_fov) ** 2)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['transit_offset_pos'], 'score': [target_dist], 'passed': [int(target_dist < offset_err)]}, orient='columns')],
                                       ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['core_flux_snr'], 'score': [core_flux_snr], 'passed': [1 if core_flux_snr > 3 else np.nan] }, orient='columns')],
                                       ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['halo_flux_snr'], 'score': [halo_flux_snr], 'passed': [1 if halo_flux_snr > 3 else np.nan] }, orient='columns')],
                                       ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['og_score'], 'score': [og_score], 'passed': [og_score < 1 if core_flux_snr > 3 else np.nan] }, orient='columns')],
                                       ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['centroids_ra_snr'], 'score': [centroids_ra_snr], 'passed': [int(np.abs(centroids_ra_snr) < 3)] }, orient='columns')],
                                       ignore_index=True)
                metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
                    {'metric': ['centroids_dec_snr'], 'score': [centroids_dec_snr], 'passed': [int(np.abs(centroids_dec_snr) < 3)] }, orient='columns')],
                                       ignore_index=True)
        if kepler_stats is not None and np.isfinite(kepler_stats['bootstrap_fap']):
            bootstrap_fap = kepler_stats['bootstrap_fap']
        else:
            bootstrap_fap = Watson.compute_bootstrap_fap(lc.time.value, lc.flux.value, period, duration / 60 / 24,
                                         StarInfo(radius=star_df.iloc[0]['radius'], mass=star_df.iloc[0]['mass']),
                                         lc.flux_err.value, bootstrap_scenarios=bootstrap_scenarios)
        metrics_df = pd.concat([metrics_df, pd.DataFrame.from_dict(
            {'metric': ['bootstrap_fap'], 'score': [bootstrap_fap], 'passed': [int(bootstrap_fap <= 0.1)]},
            orient='columns')], ignore_index=True)
        metrics_df.to_csv(self.data_dir + '/metrics.csv')
        #self.plot_nb_stars(self.data_dir, mission, id, lc, period, t0, duration, depth / 1000, cpus)
        if legacy_report and not only_summary:
            plot_transits_inputs = []
            for index, transit_times in enumerate(transit_t0s_list):
                plot_transits_inputs.append(SingleTransitProcessInput(self.data_dir, str(id), index, lc_file, lc_data_file,
                                                                      tpfs_dir, apertures, transit_times, primary_depth,
                                                                      duration, period, rp_rstar, a_rstar, transits_mask))
            with multiprocessing.Pool(processes=cpus, initializer=_one_blas_thread_per_worker) as pool:
                pool.map(Watson.plot_single_transit, plot_transits_inputs)
        if iatson_enabled:
            logging.info("Running WATSON-NET")
            iatson_store_dir = self.data_dir + '/iatson'
            if not os.path.exists(iatson_store_dir):
                os.mkdir(iatson_store_dir)
            try:
                predictions_df, original_df, branches_df, values_df = (
                    self.run_iatson(id, period, duration, t0, depth, self.data_dir, star_file,
                                    lc_file, transits_mask, plot_inputs=iatson_inputs_save))
                predictions_df.to_csv(f'{self.data_dir}/iatson_predictions.csv')
                original_df.to_csv(f'{self.data_dir}/iatson_averages.csv')
                branches_df.to_csv(f'{self.data_dir}/iatson_explain_branches.csv')
                values_df.to_csv(f'{self.data_dir}/iatson_explain_values.csv')
            except Exception as e:
                logging.exception("A problem was found when running WATSON-NET.")
        if gpt_enabled:
            try:
                gpt_result, gpt_content = self.run_gpt4o(gpt_api_key)
                gpt_df = pd.DataFrame.from_dict({'prediction': [gpt_result], 'content': [gpt_content]}, orient='columns')
                gpt_df.to_csv(self.data_dir + '/gpt.csv')
            except:
                logging.exception("GPT analysis failed")
        return transit_t0s_list, summary_t0s_indexes

    @staticmethod
    def encode_image(image_path):
        """Read an image file and return its base64 encoding.

        Parameters
        ----------
        image_path : str
            Path to the image file.

        Returns
        -------
        str
            Base64-encoded string of the image.
        """
        with open(image_path, "rb") as image_file:
            return base64.b64encode(image_file.read()).decode("utf-8")

    def run_gpt4o(self, api_key):
        """Run GPT-4o classification on folded transit vetting plots.

        Parameters
        ----------
        api_key : str
            OpenAI API key.

        Returns
        -------
        tuple of (str, str)
            Binary classification result and full GPT response text.
        """
        base64_image_cadences = Watson.encode_image(f'{self.data_dir}/folded_cadences.png')
        base64_image_odd_even = Watson.encode_image(f'{self.data_dir}/odd_even_folded_curves.png')
        base64_image_offset = Watson.encode_image(f'{self.data_dir}/source_offsets.png')
        openai_client = OpenAI(api_key=api_key)
        completion = openai_client.chat.completions.create(
            model="gpt-4o",
            messages=[
                {"role": "system",
                 "content": "You are an exoplanets expert capable of analyzing transiting candidates vetting " + \
                            "reports to assess whether they are False Positives or not."},
                {"role": "user", "content": [
                    {"type": "text",
                     "text": "Image 1 contains the folded focused light curve around the candidate transit for " + \
                             "several curves with different exposure times. The transit shape has to be consistent among " + \
                             "the three possible curves. One or two of the three curves might be missing due to lack of " + \
                             "data and the missing ones should be ignored in those cases." + \
                             " Image 2 show 3 plots. 1) Top is the folded curve with the candidate's period " + \
                             "focused on the transit epoch. 2) Middle is the folded curve at the secondary event epoch, with the same " + \
                             "period. That is, a possible occultation of the object. 3) Bottom, the odd / even folded curve where their subtraction" + \
                             " is plotted. " + \
                             "Whenever Image 2, plot 2 shows a transit dip instead of " + \
                             "a baseline, or there is a significant transit depth in Image 2, plot 3, the candidate is a false positive. " +\
                             "Image 3 plots a target pixel file of a star where a transit candidate signal was found. " + \
                             "The image shows a top panel where a blue star where the target is located, a red dot which " + \
                             "points to the place where the signal is spotted in the field of view, rounded by an orange " + \
                             "circle showing the signal placement error. Additionally, several panels are placed at the " + \
                             "bottom. Left side we plot the centroids shift for the right ascension. Right we plot the " + \
                             "centroids shift for the declination. Left below we plot the optical core transit depth and " + \
                             "at the bottom right the optical halo transit depth. Whenever the halo transit depth is deeper " + \
                             "than core transit depth, the candidate is a false positive. Also, whenever the target blue star " + \
                             "is outside the orange circle, the candidate is probably a false positive. Whenever the right " + \
                             "ascension or declination centroid shift deviate from the baseline, we also would have a false " + \
                             "positive. Your should report a per-image analysis and a last sentence only containing a 1 " + \
                             "(true positive) or 0 (false positive). Please the output should not contain special characters" +\
                             " like %, *, {, }, etc."

                     }, {"type": "image_url", "image_url": {"url": f"data:image/png;base64,{base64_image_cadences}"}},
                    {"type": "image_url", "image_url": {"url": f"data:image/png;base64,{base64_image_odd_even}"}},
                    {"type": "image_url", "image_url": {"url": f"data:image/png;base64,{base64_image_offset}"}}
                ]}
            ], temperature=0.0
        )
        gpt_result = completion.choices[0].message.content
        return gpt_result[-1], gpt_result

    @staticmethod
    def run_iatson(target_id, period, duration, epoch, depth_ppt, watson_dir, star_filename, lc_filename, transits_mask,
                   plot_inputs=False, batch_size=1):
        """Run IATSON neural network vetting on a candidate.

        Parameters
        ----------
        target_id : str
            Target identifier.
        period : float
            Orbital period in days.
        duration : float
            Transit duration in minutes.
        epoch : float
            Mid-transit epoch.
        depth_ppt : float
            Transit depth in ppt.
        watson_dir : str
            Watson output data directory.
        star_filename : str
            Path to the star properties file.
        lc_filename : str
            Path to the light curve file.
        transits_mask : list
            List of transit masks to apply.
        plot_inputs : bool
            Whether to generate diagnostic plots.
        batch_size : int
            Batch size for IATSON inference.

        Returns
        -------
        tuple
            Predictions DataFrame, first-row summary, branch results, and value results DataFrames.
        """
        home_path = f'{os.path.expanduser("~")}/.watson'
        if not os.path.exists(home_path):
            os.mkdir(home_path)
        iatson_dir = watson_dir + '/iatson'
        if not os.path.exists(iatson_dir):
            os.mkdir(iatson_dir)
        iatson_model_root_path = f'{home_path}/1.0.1/'
        if not os.path.exists(iatson_model_root_path) or len(os.listdir(iatson_model_root_path)) != 13:
            r = requests.get("https://www.dropbox.com/scl/fi/1vjkqnffgj886nuyvepfs/1.0.1.zip?rlkey=5zxisxu4g5b8s0kgv3jnqte8j&st=cm1ycf1x&dl=1")
            z = zipfile.ZipFile(io.BytesIO(r.content))
            z.extractall(f'{iatson_model_root_path}/')
        calibrated_model_path = 'IATSON_planet_cal_isotonic.pkl'
        iatson = IATSON_planet({0: 'planet_transit', 1: 'planet', 2: 'fp', 3: 'fa', 4: 'tce', 5: 'tce_secondary',
                                6: 'tce_centroids_offset', 7: 'tce_source_offset', 8: 'tce_og', 9: 'tce_odd_even',
                                10: 'none', 11: 'EB', 12: 'bckEB'},
                               ['planet_transit', 'planet', 'fp', 'fa', 'tce', 'tce_og',
                                'tce_secondary', 'tce_source_offset', 'tce_centroids_offset', 'tce_odd_even', 'none',
                                'EB', 'bckEB'],
                               {'fp': [0], 'fa': [0], 'planet': [1], 'planet_transit': [1], 'tce': [0],
                                'tce_centroids_offset': [0],
                                'tce_source_offset': [0], 'tce_secondary': [0], 'tce_og': [0], 'tce_odd_even': [0],
                                'none': [0],
                                'EB': [0], 'bckEB': [0], 'candidate': [0], 'tce_candidate': [0]}, HyperParams(),
                               mode="all") \
            .build(use_transformers=False, transformer_blocks=1, transformer_heads=2)
        predictions_df, injected_objects_df = iatson.predict_watson(target_id, period, duration / 60, epoch, depth_ppt, watson_dir,
                                                             star_filename, lc_filename, transits_mask=transits_mask,
                                                             cv_dir=f"{iatson_model_root_path}",
                                                             plot_inputs=plot_inputs,
                                                             calibrator_path=f'{calibrated_model_path}',
                                                             batch_size=batch_size, explain=True)
        result_df = predictions_df.groupby(['object_id'])[['prediction_value', 'prediction_value_cal']].agg(['mean', 'std'])
        result_df.columns = ['_'.join(col) for col in result_df.columns]
        result_df = result_df.reset_index()
        original_prediction_value = result_df.loc[result_df['object_id'] == target_id, 'prediction_value_mean'].iloc[0]
        original_prediction_value_cal = result_df.loc[result_df['object_id'] == target_id, 'prediction_value_cal_mean'].iloc[0]
        branches_results_df = result_df.loc[(result_df['object_id'] != target_id) & (result_df['object_id'].str.contains('branch'))]
        values_results_df = result_df.loc[(result_df['object_id'] != target_id) & (result_df['object_id'].str.contains('value'))]
        branches_results_df.loc[:, 'prediction_value_mean'] = original_prediction_value - branches_results_df.loc[:, 'prediction_value_mean']
        values_results_df.loc[:, 'prediction_value_mean'] = values_results_df.loc[:, 'prediction_value_mean'] - original_prediction_value
        branches_results_df.loc[:, 'prediction_value_cal_mean'] = original_prediction_value_cal - branches_results_df.loc[:, 'prediction_value_cal_mean']
        values_results_df.loc[:, 'prediction_value_cal_mean'] = values_results_df.loc[:, 'prediction_value_cal_mean'] - original_prediction_value_cal
        first_row_df = result_df.iloc[:1]
        branches_results_df = branches_results_df.sort_values(by='prediction_value_cal_mean', ascending=True)
        values_results_df = values_results_df.sort_values(by='prediction_value_cal_mean', ascending=True)
        return predictions_df, first_row_df, branches_results_df, values_results_df

    @staticmethod
    def initialize_lc_and_tpfs(id, lc_file, lc_data_file, tpfs_dir, transits_mask=None):
        """Load light curve and target pixel files from disk.

        Parameters
        ----------
        id : str
            Target identifier.
        lc_file : str
            Path to the light curve CSV file.
        lc_data_file : str
            Path to the light curve data CSV file (centroids, motion).
        tpfs_dir : str
            Directory containing target pixel files.
        transits_mask : list or None
            List of transit masks to apply.

        Returns
        -------
        tuple of (TessLightCurve, DataFrame, DataFrame, list)
            Light curve, raw lc data, normalized lc data, and list of TPFs.
        """
        if transits_mask is None:
            transits_mask = []
        mission, mission_prefix, mission_int_id = LcBuilder().parse_object_info(id)
        lc = pd.read_csv(lc_file, header=0)
        lc_data = None
        lc_data_norm = None
        if os.path.exists(lc_data_file):
            lc_data = pd.read_csv(lc_data_file, header=0)
            lc_data_norm = Watson.normalize_lc_data(lc_data)
            if 'quality' in lc_data.columns:
                lc_data = lc_data.drop('quality', axis='columns')
        time, flux, flux_err = lc["time"].values, lc["flux"].values, lc["flux_err"].values
        for transit_mask in transits_mask:
            logging.info('* Transit mask with P=%.2f d, T0=%.2f d, Dur=%.2f min *', transit_mask["P"],
                         transit_mask["T0"], transit_mask["D"])
            time, flux, flux_err = LcbuilderHelper.mask_transits(time, flux,  transit_mask["P"],
                                                                 transit_mask["D"] / 60 / 24, transit_mask["T0"],
                                                                 flux_err)
        lc = TessLightCurve(time=time, flux=flux, flux_err=flux_err, quality=np.zeros(len(time)))
        tpfs = []
        if os.path.exists(tpfs_dir):
            for tpf_file in sorted(os.listdir(tpfs_dir)):
                tpf = TessTargetPixelFile(tpfs_dir + "/" + tpf_file) if mission == lcbuilder.constants.MISSION_TESS else \
                    KeplerTargetPixelFile(tpfs_dir + "/" + tpf_file)
                for transit_mask in transits_mask:
                    mask = foldedleastsquares.transit_mask(tpf.time.value, transit_mask["P"], transit_mask["D"] / 60 / 24,
                                                           transit_mask["T0"])
                    new_tpf = tpf[~mask]
                    new_tpf.path = tpf.path
                    tpf = new_tpf
                tpfs.append(tpf)
        return lc, lc_data, lc_data_norm, tpfs

    @staticmethod
    def normalize_lc_data(lc_data):
        """Center centroids and motion data by subtracting chunk medians.

        Parameters
        ----------
        lc_data : DataFrame
            Light curve data containing ``centroids_x``, ``centroids_y``,
            ``motion_x``, and ``motion_y`` columns.

        Returns
        -------
        DataFrame
            Normalized copy of the input data.
        """
        logging.info("Normalizing lc_data")
        lc_data_copy = lc_data.copy()
        time = lc_data_copy["time"].to_numpy()
        dif = time[1:] - time[:-1]
        jumps = np.where(np.abs(dif) > 0.2)[0]
        jumps = np.append(jumps, len(lc_data_copy))
        previous_jump_index = 0
        for jumpIndex in jumps:
            token = lc_data_copy["centroids_x"][previous_jump_index:jumpIndex]
            lc_data_copy.loc[previous_jump_index:jumpIndex, "centroids_x"] = token - np.nanmedian(token)
            token = lc_data_copy["centroids_y"][previous_jump_index:jumpIndex]
            lc_data_copy.loc[previous_jump_index:jumpIndex, "centroids_y"] = token - np.nanmedian(token)
            token = lc_data_copy["motion_x"][previous_jump_index:jumpIndex]
            lc_data_copy.loc[previous_jump_index:jumpIndex, "motion_x"] = token - np.nanmedian(token)
            token = lc_data_copy["motion_y"][previous_jump_index:jumpIndex]
            lc_data_copy.loc[previous_jump_index:jumpIndex, "motion_y"] = token - np.nanmedian(token)
            previous_jump_index = jumpIndex
        return lc_data_copy

    @staticmethod
    def plot_transits_statistics(data_dir, id, epoch, period, transits_list):
        """Plot per-transit depth statistics with odd/even discrimination.

        Parameters
        ----------
        data_dir : str
            Directory to save the plot.
        id : str
            Target identifier.
        epoch : float
            Mid-transit epoch.
        period : float
            Orbital period in days.
        transits_list : dict
            Dictionary with ``t0``, ``depth``, and ``depth_err`` arrays.
        """
        fig, axs = plt.subplots(1, 1, figsize=(12, 6), constrained_layout=True)
        fig.suptitle(str(id) + ' Transits depth analysis T0=' + str(round(epoch, 2)) + ' P=' + str(round(period, 2)) + 'd', size=18)
        transits_list_not_nan_t0s_indexes = np.argwhere(~np.isnan(transits_list["t0"])).flatten()
        transits_list_not_nan_depths_indexes = np.argwhere(~np.isnan(transits_list["depth"])).flatten()
        transits_list_not_nan_indexes = np.intersect1d(transits_list_not_nan_t0s_indexes, transits_list_not_nan_depths_indexes)
        transits_list_t0s = np.array(transits_list["t0"])[transits_list_not_nan_indexes]
        transits_list_depths = np.array(transits_list["depth"])[transits_list_not_nan_indexes]
        transits_list_depths_err = np.array(transits_list["depth_err"])[transits_list_not_nan_indexes]
        even_transits_indexes = np.argwhere((np.abs((transits_list_t0s - epoch) % (2 * period)) < 0.1) |
                                            (np.abs((transits_list_t0s - epoch) % (2 * period)) > (
                                                        2 * period) - 0.1)).flatten()
        odd_transits_indexes = np.argwhere((np.abs((transits_list_t0s - epoch) % (2 * period)) > period - 0.05) &
                                           (np.abs((transits_list_t0s - epoch) % (2 * period)) < period + 0.05)).flatten()
        axs.axhline(y=np.mean(transits_list_depths), color='purple', alpha=0.3,
                    ls='-', lw=2, label='Depth Mean')
        axs.axhline(y=np.percentile(transits_list_depths, 84), color='purple', alpha=0.3,
                    ls='--', lw=2, label='Depth 1-sigma confidence')
        axs.axhline(y=np.percentile(transits_list_depths, 18), color='purple', alpha=0.3,
                    ls='--', lw=2)
        axs.axhline(y=np.mean(transits_list_depths[even_transits_indexes]), color='blue', alpha=0.3,
                    ls='-', lw=2, label='Depth Mean Even')
        axs.axhline(y=np.mean(transits_list_depths[odd_transits_indexes]), color='red', alpha=0.3,
                    ls='-', lw=2, label='Depth Mean Odd')
        axs.errorbar(x=even_transits_indexes, y=transits_list_depths[even_transits_indexes],
                     yerr=transits_list_depths_err[even_transits_indexes],
                     fmt="o", color="blue", ecolor="cyan", label="Even transits")
        axs.errorbar(x=odd_transits_indexes, y=transits_list_depths[odd_transits_indexes],
                     yerr=transits_list_depths_err[odd_transits_indexes],
                     fmt="o", color="red", ecolor="darkorange", label="Odd transits")
        axs.legend(loc='center left', bbox_to_anchor=(1, 0.5))
        axs.set_xlabel("Transit number")
        axs.set_ylabel("Depth (ppt)")
        plt.savefig(data_dir + "/transit_depths.png")
        plt.clf()
        plt.close()
        return transits_list_not_nan_indexes

    @staticmethod
    def \
            plot_single_transit(single_transit_process_input):
        """
        Plots the single transit info: single transit focused curve, drift and background plots, small vs used aperture
        photometry and tpf flux values around the transit.
        @param single_transit_process_input: wrapper class to provide pickable inputs for multiprocessing
        """
        lc, lc_data, lc_data_norm, tpfs = Watson.initialize_lc_and_tpfs(single_transit_process_input.id,
                                                          single_transit_process_input.lc_file,
                                                          single_transit_process_input.lc_data_file,
                                                          single_transit_process_input.tpfs_dir,
                                                          transits_mask=single_transit_process_input.transits_mask)
        transit_time = single_transit_process_input.transit_times
        duration = single_transit_process_input.duration / 60 / 24
        fig = plt.figure(figsize=(24, 6), constrained_layout=True)
        fig.suptitle('Vetting of ' + str(single_transit_process_input.id) + ' single transit no. ' +
                     str(single_transit_process_input.index) +
                     ' at T0=' + str(round(transit_time, 2)) + 'd', size=26)
        gs = gridspec.GridSpec(2, 3, hspace=0.4, wspace=0.1, figure=fig)  # 2 rows, 3 columns
        ax1 = fig.add_subplot(gs[0, 0])  # First row, first column
        ax2 = fig.add_subplot(gs[0, 1])  # First row, second column
        ax3 = fig.add_subplot(gs[0, 2])  # First row, third column
        ax4 = fig.add_subplot(gs[1, 0])  # First row, third column
        ax5 = fig.add_subplot(gs[1, 1])  # First row, third column
        ax6 = fig.add_subplot(gs[1, 2])  # First row, third column
        axs = [ax1, ax2, ax3, ax4, ax5, ax6]
        sort_args = np.argsort(lc.time.value)
        time = lc.time.value[sort_args]
        flux = lc.flux.value[sort_args]
        flux_err = lc.flux_err.value[sort_args]
        plot_range = duration * 2
        zoom_mask = np.where((time > transit_time - plot_range) & (time < transit_time + plot_range))
        plot_time = time[zoom_mask]
        plot_flux = flux[zoom_mask]
        zoom_lc_data = None
        if lc_data_norm is not None:
            zoom_lc_data = lc_data_norm[(lc_data_norm["time"] > transit_time - plot_range) &
                                        (lc_data_norm["time"] < transit_time + plot_range)]
        aperture_mask = None
        chosen_aperture_lc = None
        smaller_aperture_lc = None
        eroded_aperture_mask = None
        tpf_short_framed = None
        if len(plot_time) > 0:
            for tpf in tpfs:
                tpf_zoom_mask = tpf[(tpf.time.value > transit_time - plot_range) & (tpf.time.value < transit_time +
                                                                                    plot_range)]
                if len(tpf_zoom_mask) > 0:
                    if hasattr(tpf, 'sector') and tpf.sector is not None:
                        sector = tpf.sector
                    elif hasattr(tpf, 'campaign') and tpf.campaign:
                        sector = tpf.campaign
                    else:
                        sector = tpf.quarter
                    tpf_short_framed = tpf[(tpf.time.value > transit_time - plot_range) &
                                           (tpf.time.value < transit_time + plot_range)]
                    if len(tpf_short_framed) == 0:
                        break
                    if not isinstance(single_transit_process_input.apertures, (dict)) and \
                            np.isnan(single_transit_process_input.apertures):
                        chosen_aperture_lc = lc
                        smaller_aperture_lc = lc
                        aperture_mask = [[]]
                    else:
                        author, cadence = Watson.get_author_cadence_from_tpf_name(tpf)
                        aperture = Watson.get_aperture_for_sector(single_transit_process_input.apertures, sector, author, cadence)
                        if len(aperture) > 0:
                            aperture_mask = ApertureExtractor.from_pixels_to_boolean_mask(
                                aperture, tpf.column, tpf.row, tpf.shape[2], tpf.shape[1])
                            eroded_aperture_mask = ndimage.binary_erosion(aperture_mask)
                            chosen_aperture_lc = tpf.to_lightcurve(aperture_mask=aperture_mask)
                    if eroded_aperture_mask is not None and True in eroded_aperture_mask:
                        smaller_aperture_lc = tpf.to_lightcurve(aperture_mask=eroded_aperture_mask)
                    break
            single_transit_file = single_transit_process_input.data_dir + "/single_transit_" + \
                                  str(single_transit_process_input.index) + "_T0_" + str(transit_time) + ".png"
            tpf_single_transit_file = single_transit_process_input.data_dir + "/tpf_single_transit_" + \
                                      str(single_transit_process_input.index) + "_T0_" + str(transit_time) + ".png"
            t1 = transit_time - duration / 2
            t4 = transit_time + duration / 2
            model_time, model_flux = Watson.get_transit_model(duration, transit_time,
                                                              (transit_time - plot_range,
                                                               transit_time + plot_range),
                                                              single_transit_process_input.depth,
                                                              single_transit_process_input.period,
                                                              single_transit_process_input.rp_rstar,
                                                              single_transit_process_input.a_rstar)
            momentum_dumps_lc_data = None
            if zoom_lc_data is not None and not zoom_lc_data["quality"].isnull().all():
                momentum_dumps_lc_data = zoom_lc_data[np.bitwise_and(zoom_lc_data["quality"].to_numpy(),
                                                                     constants.MOMENTUM_DUMP_QUALITY_FLAG) >= 1]

            axs[0].plot(model_time, model_flux, color="red")
            axs[0].scatter(plot_time, plot_flux, color="darkorange", label="Photometry used aperture")
            axs[0].set_xlim([transit_time - plot_range, transit_time + plot_range])
            axs[0].set_title("Single Transit")
            if momentum_dumps_lc_data is not None and len(momentum_dumps_lc_data) > 0:
                first_momentum_dump = True
                for index, momentum_dump_row in momentum_dumps_lc_data.iterrows():
                    if first_momentum_dump:
                        axs[0].axvline(x=momentum_dump_row["time"], color='purple', alpha=0.3,
                                       ls='--', lw=2, label='Momentum dump')
                        first_momentum_dump = False
                    else:
                        axs[0].axvline(x=momentum_dump_row["time"], color='purple', alpha=0.3,
                                       ls='--', lw=2)
            axs[0].legend(loc='upper left')
            axs[0].set_xlim([transit_time - plot_range, transit_time + plot_range])
            axs[0].set_xlabel("Time (d)")
            axs[0].set_ylabel("Flux norm.")
            if zoom_lc_data is not None:
                axs[1].scatter(zoom_lc_data["time"], zoom_lc_data["motion_x"], color="red",
                               label="X-axis motion")
                axs[1].scatter(zoom_lc_data["time"], zoom_lc_data["centroids_x"],
                               color="black", label="X-axis centroids")
                axs[1].axvline(x=transit_time - duration / 2, color='r', label='T1')
                axs[1].axvline(x=transit_time + duration / 2, color='r', label='T4')
                axs[1].legend(loc='upper left')
            axs[1].set_xlim([transit_time - plot_range, transit_time + plot_range])
            axs[1].set_title("X-axis drift")
            axs[1].set_xlabel("Time (d)")
            axs[1].set_ylabel("Normalized Y-axis data")
            if zoom_lc_data is not None:
                axs[2].scatter(zoom_lc_data["time"], zoom_lc_data["motion_y"], color="red",
                               label="Y-axis motion")
                axs[2].scatter(zoom_lc_data["time"], zoom_lc_data["centroids_y"],
                               color="black", label="Y-axis centroids")
                axs[2].axvline(x=t1, color='r', label='T1')
                axs[2].axvline(x=t4, color='r', label='T4')
                axs[2].legend(loc='upper left')
            axs[2].set_xlim([transit_time - plot_range, transit_time + plot_range])
            axs[2].set_title("Y-axis drift")
            axs[2].set_xlabel("Time (d)")
            axs[2].set_ylabel("Normalized Y-axis data")
            if smaller_aperture_lc is not None:
                axs[3].plot(model_time, model_flux, color="red")
                axs[3].set_xlim([transit_time - plot_range, transit_time + plot_range])
                axs[3].set_title("SAP comparison")
                axs[3].set_xlim([transit_time - plot_range, transit_time + plot_range])
                axs[3].set_xlabel("Time (d)")
                axs[3].set_ylabel("Flux norm.")
                chosen_aperture_lc.flux, _ = LcbuilderHelper.detrend(chosen_aperture_lc.time.value,
                                                                  chosen_aperture_lc.flux.value, 0.75,
                                                                  check_cadence=True, method="biweight")
                smaller_aperture_lc.flux, _ = LcbuilderHelper.detrend(smaller_aperture_lc.time.value,
                                                                  smaller_aperture_lc.flux.value, 0.75,
                                                                  check_cadence=True, method="biweight")
                chosen_aperture_lc = chosen_aperture_lc[
                    (chosen_aperture_lc.time.value - plot_range < transit_time) &
                    (chosen_aperture_lc.time.value + plot_range > transit_time)]
                smaller_aperture_lc = smaller_aperture_lc[
                    (smaller_aperture_lc.time.value - plot_range < transit_time) &
                    (smaller_aperture_lc.time.value + plot_range > transit_time)]
                axs[3].scatter(chosen_aperture_lc.time.value, chosen_aperture_lc.flux.value, color="darkorange",
                               label="Photometry used aperture")
                axs[3].scatter(smaller_aperture_lc.time.value, smaller_aperture_lc.flux.value,
                               color="c", label="Photometry smaller aperture")
            axs[3].legend(loc='upper left')
            if tpf_short_framed is not None:
                axs[4] = tpf_short_framed.plot(axs[4], aperture_mask=aperture_mask)
                axs[4].set_title("TPF apertures comparison")
                if smaller_aperture_lc is not None:
                    parsed_aperture = tpf_short_framed._parse_aperture_mask(eroded_aperture_mask)
                    for i in range(tpf_short_framed.shape[1]):
                        for j in range(tpf_short_framed.shape[2]):
                            if parsed_aperture[i, j]:
                                rect = patches.Rectangle(
                                    xy=(j + tpf_short_framed.column - 0.5, i + tpf_short_framed.row - 0.5),
                                    width=1,
                                    height=1,
                                    color='black',
                                    fill=False,
                                    hatch="\\\\",
                                )
                                axs[4].add_patch(rect)
            if zoom_lc_data is not None:
                axs[5].scatter(zoom_lc_data["time"], zoom_lc_data["background_flux"],
                               color="blue", label="Background Flux")
                axs[5].axvline(x=t1, color='r', label='T1')
                axs[5].axvline(x=t4, color='r', label='T4')
                axs[5].legend(loc='upper left')
            axs[5].set_xlim([transit_time - plot_range, transit_time + plot_range])
            axs[5].set_title("Background flux")
            axs[5].set_xlabel("Time (d)")
            axs[5].set_ylabel("Background flux (e/s)")
            plt.savefig(single_transit_file, dpi=100, bbox_inches='tight')
            plt.clf()
            plt.close()
            if tpf_short_framed is not None:
                tpf_short_framed.plot_pixels(aperture_mask=aperture_mask, markersize=1)
                plt.savefig(tpf_single_transit_file, dpi=100)
                plt.clf()
                plt.close()
                images_list = [single_transit_file, tpf_single_transit_file]
                imgs = [PIL.Image.open(i) for i in images_list]
                imgs[0] = imgs[0].resize((imgs[1].size[0],
                                          int(imgs[1].size[0] / imgs[0].size[0] * imgs[0].size[1])),
                                          PIL.Image.LANCZOS)
                img_merge = np.vstack([np.asarray(i) for i in imgs])
                img_merge = PIL.Image.fromarray(img_merge)
                img_merge.save(single_transit_file, quality=95, optimize=True)
                os.remove(tpf_single_transit_file)
            logging.info("Processed single transit plot for T0=%.2f", transit_time)
        else:
            logging.info("Not plotting single transit for T0=%.2f as the data is empty", transit_time)

    @staticmethod
    def plot_folded_curve(file_dir, id, lc, period, epoch, duration, depth, rp_rstar, a_rstar,
                          sec_depth=None, sec_depth_err=None,
                          odd_depth=None, even_depth=None):
        """
        Plots the phase-folded curve of the candidate for period, 2 * period and period / 2.
        @param file_dir: the directory to store the plot
        @param id: the target id
        @param period: the transit period
        @param epoch: the transit epoch
        @param duration: the transit duration
        @param depth: the transit depth
        """
        duration = duration / 60 / 24
        figsize = (10, 16)  # x,y
        rows = 3
        cols = 1
        fig, axs = plt.subplots(rows, cols, figsize=figsize, constrained_layout=True)
        logging.info("Preparing folded light curves for target")
        #TODO bins = None for FFI
        bins = 60
        plot_period = period
        result_axs, bin_centers, bin_means, bin_stds, snr_p_t0 = \
            Watson.compute_phased_values_and_fill_plot(id, axs[0], lc, plot_period, epoch, depth, duration, rp_rstar,
                                                       a_rstar, bins=bins)
        time_masked, flux_masked, flux_err_masked = (
            LcbuilderHelper.mask_transits(lc.time.value, lc.flux.value, period, duration * 5, epoch,
                                          lc.flux_err.value))
        lc_masked = TessLightCurve(time=time_masked, flux=flux_masked, flux_err=flux_err_masked)
        time, folded_y, folded_y_err, bin_centers, bin_means, bin_stds, bin_width, half_duration_phase = (
            Watson.compute_phased_values(lc_masked, period, epoch + period / 2, duration, bins=bins))
        axs[1].scatter(time, folded_y, 2, color="blue", alpha=0.3)
        if bins is not None and len(folded_y) > bins:
            axs[1].errorbar(bin_centers, bin_means, yerr=bin_stds / 2,
                            xerr=bin_width / 2, marker='o', markersize=2,
                            color='darkorange', alpha=1, linestyle='none')
        if sec_depth is not None and sec_depth > 0:
            sec_depth_frac = sec_depth / 1000
            sec_depth_err_frac = sec_depth_err / 1000 if sec_depth_err is not None else sec_depth_frac * 0.1
            snr_p_2t0 = Watson.compute_snr(lc.time.value, lc.flux.value, duration, period, epoch + period / 2)
            model = np.ones(len(bin_centers))
            it_indexes = np.argwhere(
                (bin_centers > 0.5 - duration / 2 / period) & (bin_centers < 0.5 + duration / 2 / period)).flatten()
            model[it_indexes] = 1 - sec_depth_frac
            axs[1].text(0.02, 0.02, f"allesfitter: {sec_depth:.4f}\u00b1{sec_depth_err:.4f} ppt",
                        transform=axs[1].transAxes, fontsize=8, color="darkgreen",
                        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.8))
        else:
            bls = BoxLeastSquares(time_masked, flux_masked, flux_err_masked)
            result = bls.power([period], np.linspace(duration / 2, duration * 1.5, 10))
            model = np.ones(len(bin_centers))
            if not np.isnan(result.depth) and result.depth > 0 and not np.isnan(result.duration):
                snr_p_2t0 = Watson.compute_snr(lc.time.value, lc.flux.value, result.duration[0], period,
                                                epoch + period / 2)
                it_indexes = np.argwhere(
                    (bin_centers > 0.5 - result.duration[0] / 2) & (bin_centers < 0.5 + result.duration[0] / 2)).flatten()
                model[it_indexes] = 1 - result.depth[0]
            else:
                snr_p_2t0 = 0.001
        if len(bin_centers) == len(model):
            axs[1].plot(bin_centers, model, color="red")
        axs[1].set_xlabel("Time (d)")
        axs[1].set_ylabel("Flux norm.")
        if len(folded_y) > 0 and np.any(~np.isnan(folded_y)):
            axs[1].set_ylim(np.nanmin(folded_y), np.nanmax(folded_y))
        time_masked, flux_masked, flux_err_masked = (
            LcbuilderHelper.mask_transits(lc.time.value, lc.flux.value, period * 2, duration * 5, epoch + period, lc.flux_err.value))
        lc_masked_0 = TessLightCurve(time=time_masked, flux=flux_masked, flux_err=flux_err_masked)
        time_0, folded_y_0, folded_y_err_0, bin_centers_0, bin_means_0, bin_stds_0, bin_width_0, half_duration_phase_0 = (
            Watson.compute_phased_values(lc_masked_0, period, epoch, duration, bins=bins))
        time_masked, flux_masked, flux_err_masked = (
            LcbuilderHelper.mask_transits(lc.time.value, lc.flux.value, period * 2, duration * 5, epoch,
                                          lc.flux_err.value))
        lc_masked_1 = TessLightCurve(time=time_masked, flux=flux_masked, flux_err=flux_err_masked)
        time_1, folded_y_1, folded_y_err_1, bin_centers_1, bin_means_1, bin_stds_1, bin_width_1, half_duration_phase_1 = (
            Watson.compute_phased_values(lc_masked_1, period, epoch, duration, bins=bins))
        # axs[2].scatter(time_0, folded_y_0, 2, color="blue", alpha=0.3)
        # axs[2].scatter(time_1, folded_y_1, 2, color="red", alpha=0.3)
        if bins is not None and len(folded_y_0) > bins:
            axs[2].scatter(bin_centers_0, bin_means_0, 12, marker='o', color='blue', alpha=1)
            axs[2].scatter(bin_centers_1, bin_means_1, 12, marker='o', color='red', alpha=1)
            if len(bin_means_0) == len(bin_means_1):
                bins_avg = 1 - (bin_means_0 - bin_means_1)
                bins_stds_avg = (bin_stds_0 + bin_stds_1) / 2
                axs[2].errorbar(bin_centers_0, bins_avg, yerr=bins_stds_avg / 2,
                                xerr=bin_width_0 / 2, marker='o', markersize=2,
                                color='darkorange', alpha=1, linestyle='none')
            if odd_depth is not None and even_depth is not None:
                diff = abs(odd_depth - even_depth)
                model_odd = np.ones(len(bin_centers_0))
                model_even = np.ones(len(bin_centers_0))
                half_phase = half_duration_phase_0
                it_idx = np.argwhere((bin_centers_0 > 0.5 - half_phase) & (bin_centers_0 < 0.5 + half_phase)).flatten()
                model_even[it_idx] = 1 - even_depth / 1000
                model_odd[it_idx] = 1 - odd_depth / 1000
                axs[2].plot(bin_centers_0, model_even, color='blue', ls='--', alpha=0.6, lw=1.5)
                axs[2].plot(bin_centers_0, model_odd, color='red', ls='--', alpha=0.6, lw=1.5)
                axs[2].text(0.02, 0.02,
                            f"allesfitter: odd={odd_depth:.4f} even={even_depth:.4f} ppt, \u0394={diff:.4f} ppt",
                            transform=axs[2].transAxes, fontsize=8, color="darkgreen",
                            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.8))
        # bls = BoxLeastSquares(bin_centers_0, bins_avg, bins_stds_avg)
        # result = bls.power([1], np.linspace(duration / period / 2, duration / period * 1.5, 10))
        # model = np.ones(100)
        # it_indexes = np.argwhere((bin_centers_0 > 0.5 - result.duration[0] / 2) & (bin_centers_0 < 0.5 + result.duration / 2)).flatten()
        # model[it_indexes] = 1 - result.depth[0]
        # axs[2].plot(bin_centers_0, model, color="red")
        axs[2].set_xlabel("Time (d)")
        axs[2].set_ylabel("Flux norm.")
        if len(folded_y_0) > 0 and np.any(~np.isnan(folded_y_0)):
            axs[2].set_ylim(np.nanmin(folded_y_0), np.nanmax(folded_y_0))
        # plot_period = period / 2
        # time_masked, flux_masked, flux_err_masked = \
        #     LcbuilderHelper.mask_transits(lc.time.value, lc.flux.value, period, duration * 5, epoch, lc.flux_err.value)
        # lc_masked = TessLightCurve(time=time_masked, flux=flux_masked, flux_err=flux_err_masked)
        # result_axs, bin_centers, bin_means, bin_stds, snr_p2_t0 = \
        #     Watson.compute_phased_values_and_fill_plot(id, axs[2][0], lc_masked, plot_period, epoch, depth, duration, rp_rstar,
        #                                                a_rstar, bins=bins)
        # result_axs, bin_centers, bin_means, bin_stds, snr_p2_t02 = \
        #     Watson.compute_phased_values_and_fill_plot(id, axs[2][1], lc_masked, plot_period, epoch + plot_period / 2, depth, duration,
        #                                            rp_rstar, a_rstar, bins=bins)
        plt.savefig(file_dir + "/odd_even_folded_curves.png", dpi=200)
        fig.clf()
        plt.close(fig)
        # The empty bins are dropped, and few points are not binned: compare both curves at the same phases
        correlation = np.nan
        if len(bin_means_0) > 1 and len(bin_means_1) > 1:
            correlation, p_value = pearsonr(bin_means_0, np.interp(bin_centers_0, bin_centers_1, bin_means_1))
        return snr_p_t0, snr_p_2t0, correlation

    @staticmethod
    def plot_all_folded_cadences(file_dir, mission_prefix, mission, id, lc, sectors, period, epoch, duration, depth, rp_rstar,
                                 a_rstar, transits_mask, cpus=os.cpu_count() - 1):
        """Plot folded light curve for all cadences (fast, short, long).

        Parameters
        ----------
        file_dir : str
            Directory to save the output PNG.
        mission_prefix : str
            Mission prefix (e.g. ``'TIC'``, ``'KIC'``).
        mission : str
            Mission name.
        id : str
            Target identifier.
        lc : LightCurve
            Light curve object.
        sectors : list of int
            Sectors, quarters, or campaigns.
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        duration : float
            Transit duration in minutes.
        depth : float
            Transit depth in ppt.
        rp_rstar : float
            Planet-to-star radius ratio.
        a_rstar : float
            Semi-major axis in stellar radii.
        transits_mask : list
            List of transit masks to apply.
        cpus : int
            Number of CPU cores to use.

        Returns
        -------
        dict
            SNR values keyed by cadence name.
        """
        bins = 100
        fig, axs = plt.subplots(3, 1, figsize=(10, 15))
        duration = duration / 60 / 24
        duration_to_period = duration / period
        cadences = ['fast', 'short', 'long']
        epoch = LcbuilderHelper.correct_epoch(mission, epoch)
        snrs = {}
        for index, cadence in enumerate(cadences):
            lc = None
            found_sectors = []
            axs[index].set_title(mission_prefix + " " + str(id) + " " + str(found_sectors) + ": " + cadence)
            if mission == lcbuilder.constants.MISSION_TESS and cadence == 'long':
                author = "TESS-SPOC"
                lcs = lightkurve.search_lightcurve(
                    mission_prefix + " " + str(id),
                    mission=mission,
                    sector=sectors,
                    campaign=sectors,
                    quarter=sectors,
                    author=author,
                    cadence=cadence
                ).download_all(download_dir=os.path.expanduser('~') + '/' + LIGHTKURVE_CACHE_DIR)
            elif mission == lcbuilder.constants.MISSION_TESS and cadence != 'long':
                author = "SPOC"
                lcs = lightkurve.search_lightcurve(
                    mission_prefix + " " + str(id),
                    mission=mission,
                    sector=sectors,
                    campaign=sectors,
                    quarter=sectors,
                    author=author,
                    cadence=cadence
                ).download_all(download_dir=os.path.expanduser('~') + '/' + LIGHTKURVE_CACHE_DIR)
            elif mission == lcbuilder.constants.MISSION_KEPLER:
                author = "Kepler"
                lcs = lightkurve.search_lightcurve(
                    mission_prefix + " " + str(id),
                    mission=mission,
                    quarter=sectors,
                    author=author,
                    cadence=cadence
                ).download_all(download_dir=os.path.expanduser('~') + '/' + LIGHTKURVE_CACHE_DIR)
            elif mission == lcbuilder.constants.MISSION_K2:
                author = "K2"
                lcs = lightkurve.search_lightcurve(
                    mission_prefix + " " + str(id),
                    mission=mission,
                    campaign=sectors,
                    author=author,
                    cadence=cadence
                ).download_all(download_dir=os.path.expanduser('~') + '/' + LIGHTKURVE_CACHE_DIR)
            if lcs is None:
                continue
            matching_objects = []
            for i in range(0, len(lcs.data)):
                if lcs.data[i].label == mission_prefix + " " + str(id):
                    if lc is None:
                        lc = lcs.data[i].normalize()
                    else:
                        lc = lc.append(lcs.data[i].normalize())
                else:
                    matching_objects.append(lcs.data[i].label)
            if lc is None:
                continue
            else:
                if mission == lcbuilder.constants.MISSION_TESS:
                    found_sectors = lcs.sector
                elif mission == lcbuilder.constants.MISSION_KEPLER:
                    found_sectors = lcs.quarter
                elif mission == lcbuilder.constants.MISSION_K2:
                    found_sectors = lcs.campaign
            lc = lc.remove_nans()
            lc = lc.remove_outliers(sigma_lower=float('inf'), sigma_upper=3)
            if mission == lcbuilder.constants.MISSION_K2:
                lc = lc.to_corrector("sff").correct(windows=20)
            lc.flux, _ = LcbuilderHelper.detrend(lc.time.value, lc.flux.value, duration * 4, check_cadence=True, method="biweight")
            lc = LcbuilderHelper.mask_transits_dict(lc, transits_mask)
            snr = Watson.compute_snr(lc.time.value, lc.flux.value, duration, period, epoch)
            snrs[cadence] = snr
            Watson.compute_phased_values_and_fill_plot(id, axs[index], lc, period, epoch, depth, duration,
                                                       rp_rstar, a_rstar, bins=bins)
            axs[index].set_title(mission_prefix + " " + str(id) + " " + str(found_sectors) + ": " + cadence + ". SNR=" + str(np.round(snr, 2)))
        file = file_dir + '/folded_cadences.png'
        plt.subplots_adjust(left=0.1, bottom=0.2, right=0.9, top=0.9, wspace=0.4, hspace=0.4)
        plt.savefig(file, dpi=200, bbox_inches='tight')
        plt.clf()
        plt.close()
        return snrs

    @staticmethod
    def compute_snr(time, flux, duration, period, epoch, oot_range=5):
        """Compute the signal-to-noise ratio of a folded transit.

        Parameters
        ----------
        time : array-like
            Time array.
        flux : array-like
            Flux array.
        duration : float
            Transit duration in days.
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        oot_range : float
            Out-of-transit range multiplier.

        Returns
        -------
        float
            Signal-to-noise ratio.
        """
        duration_to_period = duration / period
        lc_df = pd.DataFrame(columns=['time', 'time_folded', 'flux'])
        lc_df['time'] = time
        lc_df['flux'] = flux
        lc_df['time_folded'] = foldedleastsquares.fold(lc_df['time'].to_numpy(), period, epoch + period / 2)
        lc_df = lc_df.sort_values(by=['time_folded'], ascending=True)
        lc_it = lc_df[(lc_df['time_folded'] > 0.5 - duration_to_period / 2) &
                      (lc_df['time_folded'] < 0.5 + duration_to_period / 2)]
        lc_oot = lc_df[((lc_df['time_folded'] < 0.5 - duration_to_period) & (
                    lc_df['time_folded'] > 0.5 - duration_to_period * oot_range / 2)) |
                       ((lc_df['time_folded'] > 0.5 + duration_to_period) & (
                                   lc_df['time_folded'] < 0.5 + duration_to_period * oot_range / 2))]
        snr = (1 - lc_it['flux'].median()) * np.sqrt(len(lc_it)) / lc_oot['flux'].std()
        return snr

    @staticmethod
    def get_aperture_for_sector(apertures, sector, author=None, cadence=None):
        """Retrieve the aperture mask for a given sector, author, and cadence.

        Parameters
        ----------
        apertures : dict
            Aperture dictionary keyed by sector.
        sector : int
            Sector number.
        author : str or None
            Data author (e.g. ``'SPOC'``).
        cadence : int or None
            Cadence in seconds.

        Returns
        -------
        ndarray
            Boolean or numeric aperture mask array.
        """
        aperture = apertures[sector]
        if isinstance(aperture, dict):
            if author is not None:
                aperture = aperture[author]
            else:
                aperture = list(aperture.values())[0]
            if cadence is not None:
                if cadence in aperture:
                    aperture = aperture[cadence]
                else:
                    aperture = aperture[int(cadence)]
            else:
                aperture = list(aperture.values())[0]
        return aperture if isinstance(aperture, np.ndarray) else np.array(aperture)

    @staticmethod
    def compute_snr_folded(folded_time, folded_flux, duration, period, oot_range=5):
        """Compute SNR from already-folded time and flux arrays.

        Parameters
        ----------
        folded_time : array-like
            Folded time array (phase units).
        folded_flux : array-like
            Folded flux array.
        duration : float
            Transit duration in days.
        period : float
            Orbital period in days.
        oot_range : float
            Out-of-transit range multiplier.

        Returns
        -------
        float
            Signal-to-noise ratio.
        """
        duration_to_period = duration / period
        lc_df = pd.DataFrame(columns=['time_folded', 'flux'])
        lc_df['time_folded'] = folded_time
        lc_df['flux'] = folded_flux
        lc_it = lc_df[(lc_df['time_folded'] > 0.5 - duration_to_period / 2) &
                      (lc_df['time_folded'] < 0.5 + duration_to_period / 2)]
        lc_oot = lc_df[((lc_df['time_folded'] < 0.5 - duration_to_period) & (
                lc_df['time_folded'] > 0.5 - duration_to_period * oot_range / 2)) |
                       ((lc_df['time_folded'] > 0.5 + duration_to_period) & (
                               lc_df['time_folded'] < 0.5 + duration_to_period * oot_range / 2))]
        snr = (1 - lc_it['flux'].mean()) * np.sqrt(len(lc_it)) / lc_oot['flux'].std()
        return snr

    @staticmethod
    def get_author_cadence_from_tpf_name(tpf):
        """Extract author and cadence from a TPF filename.

        Parameters
        ----------
        tpf : TargetPixelFile
            Target pixel file object with a ``path`` attribute.

        Returns
        -------
        tuple of (str, str)
            Author name and cadence string.
        """
        tpf_file = os.path.basename(tpf.path)
        tpf_file = tpf_file.split('_')
        author = tpf_file[0]
        cadence = tpf_file[1]
        return author, cadence

    @staticmethod
    def plot_folded_tpf(fold_tpf_input):
        """Process a single TPF: compute folded metrics and produce plots.

        Parameters
        ----------
        fold_tpf_input : dict
            Dictionary with keys ``ra``, ``dec``, ``apertures``, ``lc_file``,
            ``lc_data_file``, ``tpfs_dir``, ``transits_mask``, ``period``,
            ``epoch``, ``duration``, ``mission``, ``mission_prefix``,
            ``file_dir``, ``index``, ``t0s_list``, and ``id``.

        Returns
        -------
        tuple
            Source offsets, centroid drifts, optical ghost data, folded SNR,
            and odd-even depth parameters.
        """
        pid = os.getpid()
        ra = fold_tpf_input['ra']
        dec = fold_tpf_input['dec']
        apertures = fold_tpf_input['apertures']
        lc_file = fold_tpf_input['lc_file']
        lc_data_file = fold_tpf_input['lc_data_file']
        tpfs_dir = fold_tpf_input['tpfs_dir']
        transits_mask = fold_tpf_input['transits_mask']
        period = fold_tpf_input['period']
        duration = fold_tpf_input['duration']
        duration_to_period = duration / period
        t0s_list = fold_tpf_input['t0s_list']
        epoch = fold_tpf_input['epoch']
        mission = fold_tpf_input['mission']
        mission_prefix = fold_tpf_input['mission_prefix']
        id = fold_tpf_input['id']
        file_dir = fold_tpf_input['file_dir']
        lc, lc_data, lc_data_norm, tpfs = Watson.initialize_lc_and_tpfs(mission_prefix + ' ' + str(id), lc_file,
                                                                        lc_data_file, tpfs_dir,
                                                                        transits_mask=transits_mask)
        tpf = tpfs[fold_tpf_input['index']]
        try:
            author, cadence = Watson.get_author_cadence_from_tpf_name(tpf)
        except Exception as e:
            logging.exception("Error when retrieving author and cadence")
            return None, None, None, None
        pixel_values_i = np.array(range(tpf[0].shape[1]))
        pixel_values_j = np.array(range(tpf[0].shape[2]))
        tpf_lc_data = lc_data[(lc_data['time'] >= tpf.time.value[0]) & (lc_data['time'] <= tpf.time.value[-1])].dropna()
        sector_name, sector = LcbuilderHelper.mission_lightkurve_sector_extraction(mission, tpf)
        sector = sector[0]
        if apertures is not None:
            aperture = Watson.get_aperture_for_sector(apertures, sector, author, cadence)
            if len(aperture) == 0:
                return None, None, None, None
            aperture = \
                ApertureExtractor.from_pixels_to_boolean_mask(aperture, tpf.column, tpf.row, tpf.shape[2], tpf.shape[1])
        else:
            aperture = tpf.pipeline_mask
        logging.info("Computing TPF centroids for %s %.0f", sector_name, sector)
        cadence_s = np.round(np.nanmedian(tpf.time.value[1:] - tpf.time.value[:-1]) * 3600 * 24)
        cadences_per_transit = LcbuilderHelper.estimate_transit_cadences(cadence_s, duration * 2)
        t0s_in_tpf_indexes = np.argwhere((t0s_list > tpf.time.value[0] - duration) &
                                         (t0s_list < tpf.time.value[-1] + duration)).flatten()
        if len(t0s_in_tpf_indexes) == 0:
            logging.warning("No transit was present in %s %.0f", sector_name, sector)
            return None, None, None, None
        tpf_t0s_list = t0s_list[t0s_in_tpf_indexes]
        good_quality_t0s = []
        for t0 in tpf_t0s_list:
            t0_in_tpf_indexes = \
                np.argwhere((tpf.time.value > t0 - duration) & (tpf.time.value < t0 + duration)).flatten()
            cadences_ratio = len(t0_in_tpf_indexes) / cadences_per_transit
            if cadences_ratio >= 0.75:
                good_quality_t0s.append(t0)
            else:
                tpf = tpf[(tpf.time.value < t0 - duration) | (tpf.time.value > t0 + duration)]
                tpf_lc_data = tpf_lc_data[(tpf_lc_data['time'] < t0 - duration) | (tpf_lc_data['time'] > t0 + duration)]
        if len(good_quality_t0s) == 0:
            logging.warning("There were transits T0s in %s %.0f but they had no good quality", sector_name, sector)
            return None, None, None, None
        hdu = tpf.hdu[2].header
        wcs = WCS(hdu)
        target_px = wcs.all_world2pix(ra, dec, 0)
        centroids_drift = \
            Watson.compute_centroids_for_tpf(ra, dec, lc_data, tpf, wcs, period, epoch, duration_to_period)
        snr_map, ax = Watson.plot_pixels(tpf, title=mission_prefix + ' ' + str(id) + ' ' + sector_name + ' ' +
                                                    str(sector) + ' TPF BLS Analysis',
                                         period=period, epoch=epoch, duration=duration, aperture_mask=aperture)
        tpf_bls_file = file_dir + f'/folded_tpf_{sector}_{pid}.png'
        plt.savefig(tpf_bls_file, dpi=200, bbox_inches='tight')
        plt.clf()
        plt.close()
        tpf_sub = Watson.compute_tpf_diff_image(tpf, period, epoch, duration)
        optical_ghost_data = Watson.compute_optical_ghost_data(tpf, aperture, period, epoch, duration)
        source_offset_px = Watson.light_centroid(snr_map, pixel_values_i, pixel_values_j)
        source_offset_bls = wcs.pixel_to_world(source_offset_px[1], source_offset_px[0])
        source_offset_diffimg_px = Watson.light_centroid(tpf_sub, pixel_values_i, pixel_values_j)
        source_offset_diffimg = wcs.pixel_to_world(source_offset_diffimg_px[1], source_offset_diffimg_px[0])
        fig, ax = plt.subplots(1, 2, figsize=(16, 8))
        ax[0].imshow(np.flip(snr_map, 0), cmap='viridis',
                     extent=[tpf.column, tpf.column + tpf.shape[2],
                             tpf.row, tpf.row + tpf.shape[1]])
        for i in range(aperture.shape[0]):
            for j in range(aperture.shape[1]):
                if aperture[i, j]:
                    ax[0].add_patch(patches.Rectangle((j + tpf.column, i + tpf.row),
                                                      1, 1, color='red', fill=True, alpha=0.1))
                    ax[0].add_patch(patches.Rectangle((j + tpf.column, i + tpf.row),
                                                      1, 1, color='red', fill=False, alpha=1, lw=2))
        ax[0].xaxis.set_tick_params(labelsize=18)
        ax[0].yaxis.set_tick_params(labelsize=18)
        ax[0].plot(tpf.column + target_px[0] + 0.5, tpf.row + target_px[1] + 0.5, marker='*',
                   color='orange', markersize=25)
        ax[0].plot(tpf.column + source_offset_diffimg_px[1] + 0.5, tpf.row + source_offset_diffimg_px[0] + 0.5, marker='P',
                   color='white', markersize=20)
        ax[0].set_title("Differential image SNR map for " + sector_name + " " + str(sector), fontsize=20)
        ax[1].imshow(np.flip(tpf_sub, 0), cmap='viridis',
                     extent=[tpf.column, tpf.column + tpf.shape[2],
                             tpf.row, tpf.row + tpf.shape[1]])
        for i in range(aperture.shape[0]):
            for j in range(aperture.shape[1]):
                if aperture[i, j]:
                    ax[1].add_patch(patches.Rectangle((j + tpf.column, i + tpf.row),
                                                      1, 1, color='red', fill=True, alpha=0.1))
                    ax[1].add_patch(patches.Rectangle((j + tpf.column, i + tpf.row),
                                                      1, 1, color='red', fill=False, alpha=1, lw=2))
        ax[1].plot([tpf.column + 0.5 + target_px[0]], [tpf.row + 0.5 + target_px[1]], marker='*',
                   color='orange', markersize=25)
        ax[1].plot(tpf.column + source_offset_px[1] + 0.5, tpf.row + source_offset_px[0] + 0.5, marker='P',
                   color='white', markersize=20)
        ax[1].xaxis.set_tick_params(labelsize=18)
        ax[1].yaxis.set_tick_params(labelsize=18)
        ax[1].set_title("Per-pixel BLS SNR map for " + sector_name + " " + str(sector), fontsize=20)
        tpf_snr_file = file_dir + f'/snr_tpf_{sector}_{pid}.png'
        plt.savefig(tpf_snr_file, dpi=200, bbox_inches='tight')
        plt.clf()
        plt.close()
        images_list = [tpf_bls_file, tpf_snr_file]
        imgs = [PIL.Image.open(i) for i in images_list]
        imgs[0] = imgs[0].resize((imgs[1].size[0],
                                  int(imgs[1].size[0] / imgs[0].size[0] * imgs[0].size[1])),
                                 PIL.Image.Resampling.LANCZOS)
        img_merge = np.vstack([np.asarray(i) for i in imgs])
        img_merge = PIL.Image.fromarray(img_merge)
        img_merge.save(tpf_bls_file, quality=95, optimize=True)
        if os.path.exists(tpf_snr_file):
            os.remove(tpf_snr_file)
        return (source_offset_bls.ra.value, source_offset_bls.dec.value), \
               (source_offset_diffimg.ra.value, source_offset_diffimg.dec.value), \
               centroids_drift, optical_ghost_data

    @staticmethod
    def compute_tpf_diff_image(tpf, period, epoch, duration):
        """Compute a difference image from in-transit vs out-of-transit flux.

        Parameters
        ----------
        tpf : TargetPixelFile
            Target pixel file.
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        duration : float
            Transit duration in days.

        Returns
        -------
        ndarray
            2D difference image array.
        """
        duration_to_period = duration / period
        tpf_sub = np.zeros((tpf.shape[1], tpf.shape[2]))
        for i in np.arange(0, tpf.shape[1]):
            for j in np.arange(0, tpf.shape[2]):
                time = tpf.time.value
                pixel_flux = tpf.flux[:, i, j].value
                mask_nans = np.isnan(time * pixel_flux)
                time = time[~mask_nans]
                if len(time) > 0:
                    folded_time = foldedleastsquares.core.fold(time, period, epoch + period / 2)
                    pixel_flux = pixel_flux[~mask_nans]
                    pixel_flux, _ = LcbuilderHelper.detrend(time, pixel_flux, duration * 4, check_cadence=True, method="biweight")
                    lc_df = pd.DataFrame(columns=['time', 'flux', 'time_folded'])
                    lc_df['time'] = time
                    lc_df['time_folded'] = folded_time
                    lc_df['flux'] = pixel_flux
                    lc_df = lc_df.sort_values(by=['time_folded'], ascending=True)
                    lc_df_it = lc_df.loc[(lc_df['time_folded'] >= 0.5 - duration_to_period / 2) &
                                         (lc_df['time_folded'] <= 0.5 + duration_to_period / 2)]
                    lc_df_oot = lc_df.loc[
                        ((lc_df['time_folded'] < 0.5 - duration_to_period / 2) & (
                                lc_df['time_folded'] > 0.5 - 3 * duration_to_period / 2)) |
                        ((lc_df['time_folded'] > 0.5 + duration_to_period / 2) & (
                                lc_df['time_folded'] < 0.5 + 3 * duration_to_period / 2))]
                    tpf_fluxes_oot = lc_df_oot['flux'].to_numpy()
                    tpf_fluxes_it = lc_df_it['flux'].to_numpy()
                    tpf_sub[i, j] = (np.nanmedian(tpf_fluxes_oot) - np.nanmedian(tpf_fluxes_it)) / \
                                    np.sqrt((np.nanstd(tpf_fluxes_oot) ** 2) + (np.nanstd(tpf_fluxes_it) ** 2))
        return tpf_sub

    @staticmethod
    def compute_optical_ghost_data(tpf, aperture, period, epoch, duration):
        """Extract core and halo light curves for optical ghost diagnosis.

        Parameters
        ----------
        tpf : TargetPixelFile
            Target pixel file.
        aperture : ndarray
            Boolean aperture mask (core pixels).
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        duration : float
            Transit duration in days.

        Returns
        -------
        tuple of (ndarray, ndarray, ndarray)
            Time array, core flux, and halo flux.
        """
        halo_aperture = ndimage.binary_dilation(aperture)
        halo_aperture = np.logical_and(halo_aperture, np.logical_not(aperture))
        core_flux = np.zeros((tpf.shape[0]))
        halo_flux = np.zeros((tpf.shape[0]))
        duration_to_period = duration / period
        folded_time = foldedleastsquares.core.fold(tpf.time.value, period, epoch + period / 2)
        for i in np.arange(0, tpf.shape[1]):
            for j in np.arange(0, tpf.shape[2]):
                pixel_flux = tpf.flux[:, i, j].value
                pixel_all_nans = len(np.argwhere(np.isnan(pixel_flux))) == len(pixel_flux)
                if not pixel_all_nans:
                    nanmask = np.isnan(pixel_flux)
                    pixel_flux[nanmask] = np.nanmedian(pixel_flux)
                    if aperture[i, j]:
                        core_flux = core_flux + pixel_flux
                    if halo_aperture[i, j]:
                        halo_flux = halo_flux + pixel_flux
        core_flux = core_flux / len(np.argwhere(aperture == True))
        if len(core_flux) > 0:
            core_flux, _ = LcbuilderHelper.detrend(tpf.time.value, core_flux, duration * 4, check_cadence=True, method="biweight")
            halo_flux = halo_flux / len(np.argwhere(halo_aperture == True))
            if len(np.argwhere(~np.isnan(halo_flux))) == 0:
                halo_flux = core_flux
            else:
                halo_flux, _ = LcbuilderHelper.detrend(tpf.time.value, halo_flux, duration * 4, check_cadence=True, method="biweight")
        return (tpf.time.value, core_flux, halo_flux)

    @staticmethod
    def compute_centroids_for_tpf(ra, dec, lc_data, tpf, wcs, period, epoch, duration_to_period):
        """Compute normalized centroid shifts in RA and Dec for a TPF.

        Parameters
        ----------
        ra : float
            Right ascension in degrees.
        dec : float
            Declination in degrees.
        lc_data : DataFrame
            Light curve data with centroids and motion columns.
        tpf : TargetPixelFile
            Target pixel file.
        wcs : WCS
            World coordinate system object.
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        duration_to_period : float
            Transit duration divided by orbital period.

        Returns
        -------
        tuple of (ndarray, ndarray, ndarray)
            Time array, RA shift, and Dec shift arrays.
        """
        df = lc_data[(lc_data['time'] >= tpf.time.value[0]) & (lc_data['time'] <= tpf.time.value[-1])].dropna()
        time = df["time"].to_numpy()
        df['time_folded'] = foldedleastsquares.fold(time, period, epoch + period / 2)
        dif = time[1:] - time[:-1]
        jumps = np.where(np.abs(dif) > 0.1)[0]
        jumps = np.append(jumps, len(df))
        jumps = jumps
        previous_jump_index = 0
        df = df.sort_values(by=['time'], ascending=True).reset_index(drop=True)
        range_mult = 2
        intransit_range = duration_to_period * range_mult
        while intransit_range >= 0.5 and range_mult >= 0.5:
            intransit_range = duration_to_period * range_mult
            range_mult = range_mult - 0.5
        for jumpIndex in jumps:
            sub_df = df.loc[previous_jump_index:jumpIndex]
            sub_df_oot = sub_df[(sub_df['time_folded'] < 0.5 - intransit_range) | (
                    sub_df['time_folded'] > 0.5 + intransit_range)]
            df.loc[previous_jump_index:jumpIndex, 'centroids_x'] = (sub_df["centroids_x"] - sub_df_oot[
                "centroids_x"].median()) / np.nanstd(sub_df_oot["centroids_x"])
            df.loc[previous_jump_index:jumpIndex, 'centroids_y'] = (sub_df["centroids_y"] - sub_df_oot[
                "centroids_y"].median()) / np.nanstd(sub_df_oot["centroids_y"])
            df.loc[previous_jump_index:jumpIndex, 'motion_x'] = (sub_df["motion_x"] - sub_df_oot[
                "motion_x"].median()) / np.nanstd(sub_df_oot["motion_x"])
            df.loc[previous_jump_index:jumpIndex, 'motion_y'] = (sub_df["motion_y"] - sub_df_oot[
                "motion_y"].median()) / np.nanstd(sub_df_oot["motion_y"])
            previous_jump_index = jumpIndex + 1
        target_px = wcs.all_world2pix(ra, dec, 0)
        df['x_shift'] = df['motion_x'] - df['centroids_x'] + target_px[1]
        df['y_shift'] = df['motion_y'] - df['centroids_y'] + target_px[0]
        shift_coords = np.array([[coord.ra.value, coord.dec.value] for coord in
                                 wcs.pixel_to_world(df['x_shift'], df['y_shift'])])
        if len(shift_coords) == 0:
            return [], [], []
        shift_ra = shift_coords[:, 0] - ra
        shift_ra_std = np.nanstd(shift_ra)
        shift_ra = (shift_ra - np.nanmedian(shift_ra)) / np.nanstd(shift_ra) if shift_ra_std > 0 else np.full((len(shift_ra)), 0.0)
        shift_dec = shift_coords[:, 1] - dec
        shift_dec_std = np.nanstd(shift_dec)
        shift_dec = (shift_dec - np.nanmedian(shift_dec)) / np.nanstd(shift_dec) if shift_dec_std > 0 else np.full((len(shift_dec)), 0.0)
        shift_time = df['time'].to_numpy()
        return shift_time, shift_ra, shift_dec

    @staticmethod
    def plot_folded_tpfs(file_dir, mission_prefix, mission, id, ra, dec, lc, lc_data, tpfs, lc_file, lc_data_file,
                         tpfs_dir, sectors, period, epoch, duration, depth, rp_rstar, a_rstar, transits_mask, t0s_list,
                         apertures, cpus=os.cpu_count() - 1):
        """Generate folded TPF plots including centroids, offsets, and optical ghost.

        Parameters
        ----------
        file_dir : str
            Directory to save output plots.
        mission_prefix : str
            Mission prefix (e.g. ``'TIC'``).
        mission : str
            Mission name.
        id : str
            Target identifier.
        ra : float
            Right ascension in degrees.
        dec : float
            Declination in degrees.
        lc : LightCurve
            Light curve object.
        lc_data : DataFrame
            Light curve data with centroids and motion.
        tpfs : list
            List of target pixel files.
        lc_file : str
            Path to light curve CSV.
        lc_data_file : str
            Path to light curve data CSV.
        tpfs_dir : str
            Directory containing TPFs.
        sectors : list of int
            Sectors to process.
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        duration : float
            Transit duration in minutes.
        depth : float
            Transit depth in ppt.
        rp_rstar : float
            Planet-to-star radius ratio.
        a_rstar : float
            Semi-major axis in stellar radii.
        transits_mask : list
            List of transit masks to apply.
        t0s_list : list
            Individual transit times.
        apertures : dict
            Aperture masks per sector.
        cpus : int
            Number of CPU cores to use.

        Returns
        -------
        tuple
            Offset RA, offset Dec, offset error, distance, core SNR, halo SNR,
            optical ghost score, and centroid SNR arrays.
        """
        duration = duration / 60 / 24
        duration_to_period = duration / period
        logging.info("Computing TPF centroids")
        tpf_fold_inputs = []
        for index, tpf in enumerate(tpfs):
            tpf_fold_inputs.append({'id': id, 'tpfs_dir': tpfs_dir, 'lc_file': lc_file, 'lc_data_file': lc_data_file,
                                    'index': index, 'duration': duration, 't0s_list': t0s_list, 'period': period,
                                    'epoch': epoch, 'transits_mask': transits_mask, 'mission': mission,
                                    'mission_prefix': mission_prefix, 'file_dir': file_dir, 'ra': ra, 'dec': dec,
                                    'apertures': apertures})
        with multiprocessing.Pool(processes=cpus, initializer=_one_blas_thread_per_worker) as pool:
            results_fold = pool.map(Watson.plot_folded_tpf, tpf_fold_inputs)
        source_offsets_diffimg = []
        source_offsets_bls = []
        centroids_offsets_ra_list = []
        centroids_offsets_dec_list = []
        centroids_offsets_time_list = []
        og_time_list = []
        og_core_flux_list = []
        og_halo_flux_list = []
        for index, tpf in enumerate(tpfs):
            if results_fold[index][0] is not None:
                source_offsets_bls.append((results_fold[index][0][0], results_fold[index][0][1]))
            if results_fold[index][1] is not None:
                source_offsets_diffimg.append((results_fold[index][1][0], results_fold[index][1][1]))
            if results_fold[index][2] is not None:
                centroids_offsets_time_list.append(results_fold[index][2][0])
                centroids_offsets_ra_list.append(results_fold[index][2][1])
                centroids_offsets_dec_list.append(results_fold[index][2][2])
            if results_fold[index][3] is not None:
                og_time_list.append(results_fold[index][3][0])
                og_core_flux_list.append(results_fold[index][3][1])
                og_halo_flux_list.append(results_fold[index][3][2])
        og_df = pd.DataFrame(columns=['time', 'time_folded', 'core_flux', 'halo_flux', 'og_flux'])
        og_df['time'] = list(chain.from_iterable(og_time_list))
        og_df['time_folded'] = foldedleastsquares.fold(og_df['time'].to_numpy(), period, epoch + period / 2)
        og_df['core_flux'] = list(chain.from_iterable(og_core_flux_list))
        og_df['halo_flux'] = list(chain.from_iterable(og_halo_flux_list))
        og_df['og_flux'] = og_df['halo_flux'] - og_df['core_flux']
        og_df.to_csv(file_dir + '/og_dg.csv')
        og_df = og_df.sort_values(by=['time_folded'], ascending=True)
        og_df = og_df[(og_df['time_folded'] > 0.5 - duration_to_period * 3) & (
                og_df['time_folded'] < 0.5 + duration_to_period * 3)]
        og_core_flux, og_core_mask = LcbuilderHelper.clip_outliers(og_df['core_flux'].to_numpy(), 5)
        og_halo_flux, og_halo_mask = LcbuilderHelper.clip_outliers(og_df['halo_flux'].to_numpy(), 5)
        og_time_folded = og_df['time_folded'].to_numpy()
        og_core_time = og_time_folded[~og_core_mask]
        og_halo_time = og_time_folded[~og_halo_mask]
        core_flux_snr = Watson.compute_snr_folded(og_core_time, og_core_flux, duration, period)
        halo_flux_snr = Watson.compute_snr_folded(og_halo_time, og_halo_flux, duration, period)
        og_score = halo_flux_snr / core_flux_snr
        bin_centers_0, bin_means_0, bin_width_0, bin_stds_0 = \
            LcbuilderHelper.bin(og_core_time, og_core_flux, 40, bin_err_mode='values_snr')
        bin_centers_1, bin_means_1, bin_width_1, bin_stds_1 = \
            LcbuilderHelper.bin(og_halo_time, og_halo_flux, 40, bin_err_mode='values_snr')
        fig, axs = plt.subplots(1, 2, figsize=(8, 3))
        axs[0].set_title("Optical ghost diagnostic core flux. SNR=" + str(np.round(core_flux_snr, 2)), fontsize=10)
        axs[0].axhline(y=1, color='r', linestyle='-', alpha=0.4)
        axs[0].scatter(og_core_time, og_core_flux, color='gray', alpha=0.2)
        if len(np.argwhere(~np.isnan(og_core_flux)).flatten()) > 0:
            axs[0].set_ylim([np.nanmin(og_core_flux), np.nanmax(og_core_flux)])
        axs[0].errorbar(bin_centers_0, bin_means_0, yerr=bin_stds_0 / 2, xerr=bin_width_0 / 2, marker='o', markersize=2,
                        color='darkorange', alpha=1, linestyle='none')
        axs[0].set_xlabel("Phase")
        axs[0].set_ylabel("Norm. flux")
        axs[1].set_title("Optical ghost diagnostic halo flux. SNR=" + str(np.round(halo_flux_snr, 2)), fontsize=10)
        axs[1].axhline(y=1, color='r', linestyle='-', alpha=0.4)
        axs[1].scatter(og_halo_time, og_halo_flux, color='gray', alpha=0.2)
        if len(np.argwhere(~np.isnan(og_halo_flux)).flatten()) > 0:
            axs[1].set_ylim([np.nanmin(og_halo_flux), np.nanmax(og_halo_flux)])
        axs[1].errorbar(bin_centers_1, bin_means_1, yerr=bin_stds_0 / 1, xerr=bin_width_1 / 2, marker='o', markersize=2,
                        color='darkorange', alpha=1, linestyle='none')
        axs[1].set_xlabel("Phase")
        axs[1].set_ylabel("Norm. flux")
        og_file = file_dir + '/optical_ghost.png'
        plt.savefig(og_file, bbox_inches='tight')
        plt.clf()
        plt.close()
        # TODO we don't manage to get a nice plot from this
        centroid_coords_df = pd.DataFrame(columns=['time', 'time_folded', 'centroids_ra', 'centroids_dec'])
        centroid_coords_df['centroids_ra'] = list(chain.from_iterable(centroids_offsets_ra_list))
        centroid_coords_df['centroids_dec'] = list(chain.from_iterable(centroids_offsets_dec_list))
        centroid_coords_df['time'] = list(chain.from_iterable(centroids_offsets_time_list))
        centroid_coords_df['time_folded'] = foldedleastsquares.fold(centroid_coords_df['time'].to_numpy(), period, epoch + period / 2)
        centroid_coords_df.to_csv(file_dir + '/centroids.csv')
        centroid_coords_df = centroid_coords_df.sort_values(by=['time_folded'], ascending=True)
        centroid_coords_df = centroid_coords_df[(centroid_coords_df['time_folded'] > 0.5 - duration_to_period * 3) &
                                                (centroid_coords_df['time_folded'] < 0.5 + duration_to_period * 3)]
        centroids_ra, centroids_ra_mask = LcbuilderHelper.clip_outliers(centroid_coords_df['centroids_ra'].to_numpy(), 5)
        centroids_dec, centroids_dec_mask = LcbuilderHelper.clip_outliers(centroid_coords_df['centroids_dec'].to_numpy(), 5)
        centroids_time_folded = centroid_coords_df['time_folded'].to_numpy()
        centroids_ra_time = centroids_time_folded[~centroids_ra_mask]
        centroids_dec_time = centroids_time_folded[~centroids_dec_mask]
        centroids_ra_snr = Watson.compute_snr_folded(centroids_ra_time, centroids_ra + 1,
                                              duration, period, epoch)
        centroids_dec_snr = Watson.compute_snr_folded(centroids_dec_time, centroids_dec + 1,
                                               duration, period, epoch)
        bin_centers_0, bin_means_0, bin_width_0, bin_stds_0 = \
            LcbuilderHelper.bin(centroids_ra_time, centroids_ra, 40, bin_err_mode='values_snr')
        bin_centers_1, bin_means_1, bin_width_1, bin_stds_1 = \
            LcbuilderHelper.bin(centroids_dec_time, centroids_dec, 40, bin_err_mode='values_snr')
        fig, axs = plt.subplots(1, 2, figsize=(8, 3))
        axs[0].set_title("Right Ascension centroid shift - SNR=" + str(np.round(centroids_ra_snr, 2)), fontsize=10)
        axs[0].axhline(y=0, color='r', linestyle='-', alpha=0.4)
        axs[0].scatter(centroids_ra_time, centroids_ra, color='gray', alpha=0.2)
        axs[0].errorbar(bin_centers_0, bin_means_0, yerr=bin_stds_0 / 2, xerr=bin_width_0 / 2, marker='o', markersize=2,
                        color='darkorange', alpha=1, linestyle='none')
        axs[0].set_xlabel("Phase")
        axs[0].set_ylabel("RA Centroid & Motion drift")
        axs[1].set_title("Declination centroid shift - SNR=" + str(np.round(centroids_dec_snr, 2)), fontsize=10)
        axs[1].axhline(y=0, color='r', linestyle='-', alpha=0.4)
        axs[1].scatter(centroids_dec_time, centroids_dec, color='gray', alpha=0.2)
        axs[1].errorbar(bin_centers_1, bin_means_1, yerr=bin_stds_1 / 2, xerr=bin_width_1 / 2, marker='o', markersize=2,
                        color='darkorange', alpha=1, linestyle='none')
        axs[1].set_xlabel("Phase")
        axs[1].set_ylabel("DEC Centroid & Motion drift")
        centroids_file = file_dir + '/centroids.png'
        plt.savefig(centroids_file, bbox_inches='tight')
        plt.clf()
        plt.close()
        # phot_source_offset_ra = ra + (centroid_coords_df_oot['centroids_ra'].median() * ra / 3600 - \
        #                         (1 / depth - 1) * centroid_coords_df_it['centroids_ra'].median() * ra / 3600) * np.cos(np.deg2rad(dec))
        # phot_source_offset_dec = dec + (centroid_coords_df_oot['centroids_dec'].median() * dec / 3600 - \
        #                         (1 / depth - 1) * centroid_coords_df_it['centroids_dec'].median() * dec / 3600)
        source_offset_diggimg_ra = np.nanmedian(np.array(source_offsets_diffimg)[:, 0])
        source_offset_diggimg_dec = np.nanmedian(np.array(source_offsets_diffimg)[:, 1])
        source_offset_diggimg_ra_err = 3 * np.nanstd(np.array(source_offsets_diffimg)[:, 0])
        source_offset_diggimg_dec_err = 3 * np.nanstd(np.array(source_offsets_diffimg)[:, 1])
        source_offset_bls_ra = np.nanmedian(np.array(source_offsets_bls)[:, 0])
        source_offset_bls_dec = np.nanmedian(np.array(source_offsets_bls)[:, 1])
        source_offset_bls_ra_err = 3 * np.nanstd(np.array(source_offsets_bls)[:, 0])
        source_offset_bls_dec_err = 3 * np.nanstd(np.array(source_offsets_bls)[:, 1])
        offset_ra = np.mean([source_offset_bls_ra, source_offset_diggimg_ra])
        offset_dec = np.mean([source_offset_bls_dec, source_offset_diggimg_dec])
        offset_ra_err = np.sqrt((1/2 * source_offset_bls_ra_err) ** 2 + (1/2 * source_offset_diggimg_ra_err) ** 2)
        offset_dec_err = np.sqrt((1/2 * source_offset_bls_dec_err) ** 2 + (1/2 * source_offset_diggimg_dec_err) ** 2)
        if np.isnan(offset_ra_err) or offset_ra_err == 0.0:
            offset_ra_err = 3 * np.nanstd([source_offset_bls_ra, source_offset_diggimg_ra])
        if np.isnan(offset_dec_err) or offset_dec_err == 0.0:
            offset_dec_err = 3 * np.nanstd([source_offset_bls_dec, source_offset_diggimg_dec])
        offsets_df = pd.DataFrame(columns=['name', 'ra', 'dec', 'ra_err', 'dec_err'])
        offsets_df = pd.concat([offsets_df, pd.DataFrame.from_dict(
            {'name': ['diff_img'], 'ra': [source_offset_diggimg_ra], 'dec': [source_offset_diggimg_dec],
             'ra_err': [source_offset_diggimg_ra_err], 'dec_err': [source_offset_diggimg_dec_err]}, orient='columns')],
                              ignore_index=True)
        offsets_df = pd.concat([offsets_df, pd.DataFrame.from_dict(
            {'name': ['px_bls'], 'ra': [source_offset_bls_ra], 'dec': [source_offset_bls_dec],
             'ra_err': [source_offset_bls_ra_err], 'dec_err': [source_offset_bls_dec_err]}, orient='columns')],
                              ignore_index=True)
        offsets_df = pd.concat([offsets_df, pd.DataFrame.from_dict(
            {'name': ['mean'], 'ra': [offset_ra], 'dec': [offset_dec],
             'ra_err': [offset_ra_err], 'dec_err': [offset_dec_err]}, orient='columns')],
                              ignore_index=True)
        offsets_df.to_csv(file_dir + '/source_offsets.csv')
        for tpf in tpfs:
            sector_name, sector = LcbuilderHelper.mission_lightkurve_sector_extraction(mission, tpf)
            sector = sector[0]
            author, cadence = Watson.get_author_cadence_from_tpf_name(tpf)
            aperture = Watson.get_aperture_for_sector(apertures, sector, author=author, cadence=cadence)
            if len(aperture) > 0:
                break
        aperture = ApertureExtractor.from_pixels_to_boolean_mask(aperture, tpf.column, tpf.row, tpf.shape[2],
                                                                 tpf.shape[1])
        hdu = tpf.hdu[2].header
        wcs = WCS(hdu)
        offset_px = wcs.all_world2pix(offset_ra, offset_dec, 0)
        light_centroids_sub_offset_px = wcs.all_world2pix(source_offset_diggimg_ra, source_offset_diggimg_dec, 0)
        # phot_source_offset_px = wcs.all_world2pix(phot_source_offset_ra, phot_source_offset_dec, 0)
        source_offset_px = wcs.all_world2pix(source_offset_bls_ra, source_offset_bls_dec, 0)
        c1 = SkyCoord(ra=ra * u.degree, dec=dec * u.degree, frame='icrs')
        c2 = SkyCoord(ra=offset_ra * u.degree, dec=offset_dec * u.degree, frame='icrs')
        distance_sub_arcs = c1.separation(c2).value * 60 * 60
        target_pixels = wcs.all_world2pix(ra, dec, 0)
        ax = tpf.plot(aperture_mask=aperture)
        ax.plot([tpf.column + target_pixels[0]], [tpf.row + target_pixels[1]], marker="*", markersize=14,
                color="blue", label='target')
        offset_ra_err_sky = offset_ra_err * np.cos(np.radians(dec))
        offset_err = offset_ra_err_sky if offset_ra_err_sky > offset_dec_err else offset_dec_err
        offset_err = offset_err * 60 * 60
        offset_px_err = offset_err / LcbuilderHelper.mission_pixel_size(mission)
        circle1 = plt.Circle((tpf.column + offset_px[0], tpf.row + offset_px[1]),
                             offset_px_err, color='orange', fill=False)
        ax.add_patch(circle1)
        ax.plot([tpf.column + offset_px[0]], [tpf.row + offset_px[1]], marker="o",
                markersize=10, color="red", label='Diff image offset')
        ax.plot([tpf.column + source_offset_px[0]], [tpf.row + source_offset_px[1]], marker="*",
                markersize=4, color="green", label='Diff image offset')
        ax.plot([tpf.column + light_centroids_sub_offset_px[0]], [tpf.row + light_centroids_sub_offset_px[1]],
                marker="*", markersize=4, color="cyan", label='Diff image offset')
        # ax.plot([tpf.column + phot_source_offset_px[0]], [tpf.row + phot_source_offset_px[1]],
        #         marker="*", markersize=4, color="pink", label='Diff image offset')
        ax.set_title(mission_prefix + ' ' + str(id) + " Source offsets - " +
                     str(np.round(distance_sub_arcs, 2)) + r'$\pm$' + str(np.round(offset_err, 2)) + "''")
        offsets_file = file_dir + '/source_offsets.png'
        plt.savefig(offsets_file, dpi=200, bbox_inches='tight')
        images_list = [offsets_file, centroids_file, og_file]
        imgs = [PIL.Image.open(i) for i in images_list]
        imgs[1] = imgs[1].resize((imgs[2].size[0], imgs[2].size[1]), PIL.Image.Resampling.LANCZOS)
        imgs[0] = imgs[0].resize((imgs[1].size[0],
                                  int(imgs[1].size[0] / imgs[0].size[0] * imgs[0].size[1])),
                                 PIL.Image.Resampling.LANCZOS)
        img_merge = np.vstack([np.asarray(i) for i in imgs])
        img_merge = PIL.Image.fromarray(img_merge)
        img_merge.save(offsets_file, quality=95, optimize=True)
        os.remove(centroids_file)
        os.remove(og_file)
        return offset_ra, offset_dec, offset_err / 3600, distance_sub_arcs, core_flux_snr, halo_flux_snr, og_score, \
               centroids_ra_snr, centroids_dec_snr

    @staticmethod
    def light_centroid(snr_map, pixel_values_i, pixel_values_j):
        """Compute the light-weighted centroid from an SNR map.

        Parameters
        ----------
        snr_map : ndarray
            2D array of SNR values per pixel.
        pixel_values_i : array-like
            Row indices to consider.
        pixel_values_j : array-like
            Column indices to consider.

        Returns
        -------
        tuple of (float, float)
            Centroid row and column positions.
        """
        snr_i_0 = 0
        snr_j_0 = 0
        snr_div = 0
        for i in pixel_values_i:
            for j in pixel_values_j:
                if not np.isnan(snr_map[i, j]):
                    snr_i_0 = snr_i_0 + (snr_map[i, j] ** 2) * i
                    snr_j_0 = snr_j_0 + (snr_map[i, j] ** 2) * j
                    snr_div = snr_div + (snr_map[i, j] ** 2)
        c_i = snr_i_0 / snr_div if snr_div > 0 and not np.isnan(snr_div) else np.nan
        c_j = snr_j_0 / snr_div if snr_div > 0 and not np.isnan(snr_div) else np.nan
        #mass_center = ndimage.measurements.center_of_mass(snr_map)
        return c_i, c_j

    @staticmethod
    def plot_pixels(
            tpf,
            ax=None,
            periodogram=False,
            aperture_mask=None,
            show_flux=False,
            corrector_func=None,
            style="lightkurve",
            title=None,
            markersize=0.5,
            period=None,
            epoch=None,
            duration=1,
            dry=False,
            **kwargs,
    ):
        """Plot per-pixel light curves or periodograms in a TPF grid.

        Parameters
        ----------
        tpf : TargetPixelFile
            Target pixel file.
        ax : matplotlib.axes.Axes or None
            Matplotlib axes to plot on. Creates a new figure if None.
        periodogram : bool
            If True, plot periodograms instead of light curves.
        aperture_mask : ndarray or None
            Boolean aperture mask to highlight.
        show_flux : bool
            If True, color background by flux.
        corrector_func : callable or None
            Function to correct each pixel light curve.
        style : str
            Matplotlib style string.
        title : str or None
            Plot title.
        markersize : float
            Marker size for pixel curves.
        period : float or None
            Orbital period in days for BLS analysis.
        epoch : float or None
            Mid-transit epoch.
        duration : float
            Transit duration in days.
        dry : bool
            If True, skip actual plotting.
        **kwargs : dict
            Additional keyword arguments.

        Returns
        -------
        tuple of (ndarray, matplotlib.axes.Axes)
            SNR map and plot axes.
        """
        if style == "lightkurve" or style is None:
            style = MPLSTYLE
        if corrector_func is None:
            corrector_func = lambda x: x.remove_outliers()
        if show_flux:
            cmap = plt.get_cmap()
            norm = plt.Normalize(
                vmin=np.nanmin(tpf.flux[0].value), vmax=np.nanmax(tpf.flux[0].value)
            )
        mask = tpf._parse_aperture_mask(aperture_mask)

        with warnings.catch_warnings():
            warnings.simplefilter(
                "ignore", category=(RuntimeWarning)
            )

            # get an aperture mask for each pixel
            masks = np.zeros(
                (tpf.shape[1] * tpf.shape[2], tpf.shape[1], tpf.shape[2]),
                dtype="bool",
            )
            for i in range(tpf.shape[1] * tpf.shape[2]):
                masks[i][np.unravel_index(i, (tpf.shape[1], tpf.shape[2]))] = True

            pixel_list = []
            pixel_model_list = []
            lc = None
            bls_results = np.zeros((tpf.shape[1], tpf.shape[2])).tolist()
            for j in range(tpf.shape[1] * tpf.shape[2]):
                lc = tpf.to_lightcurve(aperture_mask=masks[j])
                lc = corrector_func(lc)
                if len(lc) > 0:
                    lc.flux, _ = LcbuilderHelper.detrend(lc.time.value, lc.flux.value, duration * 4, check_cadence=True, method="biweight")
                if period is not None:
                    duration_to_period = duration / period
                    lc_df = pd.DataFrame(columns=['time', 'time_folded', 'flux', 'flux_err'])
                    lc_df['time'] = lc.time.value
                    lc_df['time_folded'] = foldedleastsquares.core.fold(lc.time.value, period, epoch + period / 2)
                    lc_df['flux'] = lc.flux.value
                    lc_df['flux_err'] = lc.flux_err.value
                    lc_df = lc_df.sort_values(by=['time_folded'], ascending=True)
                    lc_df = lc_df[(lc_df['time_folded'] > 0.5 - duration_to_period * 3) & (lc_df['time_folded'] < 0.5 + duration_to_period * 3)]
                    lc = TessLightCurve(time=lc_df['time_folded'], flux=lc_df['flux'], flux_err=lc_df['flux_err'])
                    bls = BoxLeastSquares(lc_df['time_folded'].to_numpy(), lc_df['flux'].to_numpy(), lc_df['flux_err'].to_numpy())
                    if len(lc_df) > 0:
                        result = bls.power([1],
                                           np.linspace(duration_to_period - duration_to_period / 2, duration_to_period * 3 / 2, 10))
                        x, y = np.unravel_index(j, (tpf.shape[1], tpf.shape[2]))
                        bls_results[x][y] = result
                if periodogram:
                    try:
                        pixel_list.append(lc.to_periodogram(**kwargs))
                    except IndexError:
                        pixel_list.append(None)
                else:
                    if len(lc.remove_nans().flux) == 0:
                        pixel_list.append(None)
                        pixel_model_list.append(None)
                    else:
                        pixel_list.append(lc)
                        if period is not None:
                            model = np.ones(len(lc))
                            it_mask = np.argwhere((lc.time.value > 0.5 - duration_to_period / 2) & (lc.time.value < 0.5 + duration_to_period / 2)).flatten()
                            model[it_mask] = 1 - result['depth'][0]
                            pixel_model_list.append(model)
        if not dry:
            with plt.style.context(style):
                if ax is None:
                    fig = plt.figure()
                    ax = plt.gca()
                    set_size = True
                else:
                    fig = ax.get_figure()
                    set_size = False

                ax.get_xaxis().set_ticks([])
                ax.get_yaxis().set_ticks([])
                if periodogram:
                    ax.set(
                        title=title,
                        xlabel="Frequency / Column (pixel)",
                        ylabel="Power / Row (pixel)",
                    )
                else:
                    ax.set(
                        title=title,
                        xlabel="Time / Column (pixel)",
                        ylabel="Flux / Row (pixel)",
                    )

                gs = gridspec.GridSpec(
                    tpf.shape[1], tpf.shape[2], wspace=0.01, hspace=0.01
                )

                for k in range(tpf.shape[1] * tpf.shape[2]):
                    if pixel_list[k]:
                        x, y = np.unravel_index(k, (tpf.shape[1], tpf.shape[2]))

                        # Highlight aperture mask in red
                        if aperture_mask is not None and mask[x, y]:
                            rc = {"axes.linewidth": 4, "axes.edgecolor": "purple"}
                        else:
                            rc = {"axes.linewidth": 1}
                        with plt.rc_context(rc=rc):
                            gax = fig.add_subplot(gs[tpf.shape[1] - x - 1, y])

                        # Determine background and foreground color
                        if show_flux:
                            gax.set_facecolor(cmap(norm(tpf.flux.value[0, x, y])))
                            markercolor = "white"
                        else:
                            markercolor = "black"

                        # Plot flux or periodogram
                        if periodogram:
                            gax.plot(
                                pixel_list[k].frequency.value,
                                pixel_list[k].power.value,
                                marker="None",
                                color=markercolor,
                                lw=markersize,
                            )
                        else:
                            gax.plot(
                                pixel_list[k].time.value,
                                pixel_list[k].flux.value,
                                marker=".",
                                color=markercolor,
                                ms=markersize,
                                lw=0,
                            )
                            if period is not None:
                                gax.plot(
                                    pixel_list[k].time.value,
                                    pixel_model_list[k],
                                    marker=".",
                                    color='red',
                                    alpha=0.8,
                                    ms=markersize,
                                    lw=0,
                                )

                        gax.margins(y=0.1, x=0)
                        gax.set_xticklabels("")
                        gax.set_yticklabels("")
                        gax.set_xticks([])
                        gax.set_yticks([])

                        # add row/column numbers to start / end
                        if x == 0 and y == 0:
                            gax.set_xlabel(f"{tpf.column}")
                            gax.set_ylabel(f"{tpf.row}")
                        if x == 0 and y == tpf.shape[2] - 1:  # lower right
                            gax.set_xlabel(f"{tpf.column + tpf.shape[2] - 1}")
                        if x == tpf.shape[1] - 1 and y == 0:  # upper left
                            gax.set_ylabel(f"{tpf.row + tpf.shape[1] - 1}")

                if set_size:  # use default size when caller does not supply ax
                    fig.set_size_inches((y * 1.5, x * 1.5))
        transit_times_score = np.zeros((tpf.shape[1], tpf.shape[2])).tolist()
        duration_score = np.zeros((tpf.shape[1], tpf.shape[2])).tolist()
        depth_score = np.zeros((tpf.shape[1], tpf.shape[2])).tolist()
        residuals = np.zeros((tpf.shape[1], tpf.shape[2])).tolist()
        for k in range(tpf.shape[1] * tpf.shape[2]):
            x, y = np.unravel_index(k, (tpf.shape[1], tpf.shape[2]))
            if pixel_list[k] is None:
                residuals[x][y] = np.inf
                continue
            if bls_results[x][y] != 0:
                max_power_index = np.argwhere(bls_results[x][y].power == np.nanmax(bls_results[x][y].power)).flatten()[0]
                best_epoch = bls_results[x][y].transit_time[max_power_index]
                best_duration = bls_results[x][y].duration[max_power_index]
                best_power = bls_results[x][y].power[max_power_index]
                best_depth = bls_results[x][y].depth[max_power_index]
                residuals[x][y] = np.sqrt(np.sum((pixel_list[k].flux.value - pixel_model_list[k]) ** 2))
                transit_times_score[x][y] = best_epoch
                duration_score[x][y] = best_duration
                depth_score[x][y] = best_depth
            else:
                residuals[x][y] = np.nan
        epsilon = 1e-7
        transit_times_score = np.array(transit_times_score)
        duration_score = np.array(duration_score)
        depth_score = np.array(depth_score)
        transit_times_score = 1 / (np.abs(transit_times_score - 0.5) + epsilon)
        duration_score = 1 / (np.abs(duration_score - duration_to_period) + epsilon)
        total_score = np.sqrt(transit_times_score * duration_score * depth_score / residuals)
        total_score = np.nan_to_num(total_score, nan=np.nanmedian(total_score))
        snr_map = total_score / np.std(total_score)
        return snr_map, ax

    @staticmethod
    def plot_nb_stars(file_dir, mission, id, lc, period, epoch, duration, depth, cores=os.cpu_count()):
        """Plot folded light curves of neighbour stars in a grid.

        Parameters
        ----------
        file_dir : str
            Directory to save output plots.
        mission : str
            Mission name.
        id : str
            Target identifier.
        lc : LightCurve
            Light curve object for the target.
        period : float
            Orbital period in days.
        epoch : float
            Mid-transit epoch.
        duration : float
            Transit duration in hours.
        depth : float
            Transit depth.
        cores : int
            Number of CPU cores to use.
        """
        if mission == lcbuilder.constants.MISSION_TESS:
            pixel_size = 20.25
            star_catalog = TicStarCatalog()
            author = "TESS-SPOC"
        elif mission == lcbuilder.constants.MISSION_KEPLER:
            star_catalog = KicStarCatalog()
            pixel_size = 4
            author = "Kepler"
        elif mission == lcbuilder.constants.MISSION_K2:
            star_catalog = EpicStarCatalog()
            pixel_size = 4
            author = "K2"
        search_radius = lcbuilder.constants.CUTOUT_SIZE / 2
        star_csv_file = \
            create_star_csv(CreateStarCsvInput(None, mission, id, pixel_size, search_radius, None, star_catalog,
                                               file_dir))
        plot_grid_size = 4
        fig, axs = plt.subplots(plot_grid_size, plot_grid_size, figsize=(16, 16))
        stars_df = pd.read_csv(star_csv_file)
        stars_df = stars_df.loc[~np.isnan(stars_df['id'])]
        stars_df = stars_df.sort_values(by=['dist_arcsec'], ascending=True)
        page = 0
        file = file_dir + '/star_nb_' + str(page) + '.png'
        duration = duration / 60 / 60
        neighbour_inputs = []
        for index, star_row in stars_df.iterrows():
            neighbour_inputs.append(
                NeighbourInput(index, mission, author, round(star_row['id']), period, epoch, duration))
        with multiprocessing.Pool(processes=1, initializer=_one_blas_thread_per_worker) as pool:
            lc_dfs = pool.map(get_neighbour_lc, neighbour_inputs)
        for index, neighbour_input in enumerate(neighbour_inputs):
            star_dist = stars_df.loc[neighbour_input.index, 'dist_arcsec']
            lc_df = lc_dfs[index]
            if len(lc_df) == 0:
                continue
            axs[index // 4 % 4][index % 4].set_title(str(id) + " - " + str(np.round(star_dist, 2)))
            axs[index // 4 % 4][index % 4].scatter(lc_df['folded_time'], lc_df['flux'], color='black', alpha=0.5)
            bins = 20
            if len(lc_df) > bins:
                bin_means, bin_edges, binnumber = stats.binned_statistic(lc_df['folded_time'], lc_df['flux'],
                                                                         statistic='mean', bins=bins)
                bin_width = (bin_edges[1] - bin_edges[0])
                bin_centers = bin_edges[1:] - bin_width / 2
                axs[index // 4 % 4][index % 4].scatter(bin_centers, bin_means, color='orange')
            #axs[index // 4][index % 4].axhline(1 - depth, color="red")
            if index % (plot_grid_size * plot_grid_size) == 0 and index > 0:
                plt.savefig(file, dpi=200)
                plt.clf()
                plt.close()
                file = file_dir + '/star_nb_' + str(page) + '.png'
                if index + 1 < len(stars_df):
                    fig, axs = plt.subplots(plot_grid_size, plot_grid_size, figsize=(16, 16))
            page = index // (plot_grid_size * plot_grid_size)
        if index % (plot_grid_size * plot_grid_size) != 0:
            plt.savefig(file, dpi=200)
            plt.clf()
            plt.close()
        return

    @staticmethod
    def compute_phased_values(lc, period, epoch, duration, range=5, bins=None, bin_err_mode='flux_err'):
        """
        Phase-folds the input light curve and plots it centered in the given epoch
        @param id: the candidate name
        @param lc: the lightkurve object containing the data
        @param period: the period for the phase-folding
        @param epoch: the epoch to center the fold
        @param depth: the transit depth
        @param duration: the transit duration
        @param range: the range to be used from the midtransit time in half-duration units.
        @param bins: the number of bins
        @params bin_err_mode: either 'bin' or 'flux_err' for flux_err std.
        @return: the drawn axis and the computed bins
        """
        time = foldedleastsquares.core.fold(lc.time.value, period, epoch + period / 2)
        sort_args = np.argsort(time)
        time = time[sort_args]
        flux = lc.flux.value[sort_args]
        flux_err = lc.flux_err.value[sort_args]
        half_duration_phase = duration / 2 / period
        folded_plot_range = half_duration_phase * range
        folded_plot_range = folded_plot_range if folded_plot_range < 0.5 else 0.5
        folded_phase_zoom_mask = np.where((time > 0.5 - folded_plot_range) &
                                          (time < 0.5 + folded_plot_range))
        folded_phase = time[folded_phase_zoom_mask]
        folded_y = flux[folded_phase_zoom_mask]
        folded_y_err = flux_err[folded_phase_zoom_mask]
        folded_time = time[folded_phase_zoom_mask]
        # TODO if FFI no binning
        bin_centers, bin_means, bin_width, bin_stds = LcbuilderHelper.bin(folded_phase, folded_y, bins,
                                                                          values_err=folded_y_err,
                                                                          bin_err_mode=bin_err_mode)
        return folded_time, folded_y, folded_y_err, bin_centers, bin_means, bin_stds, bin_width, half_duration_phase

    @staticmethod
    def compute_phased_values_and_fill_plot(id, axs, lc, period, epoch, depth, duration, rp_rstar, a_rstar, range=5,
                                            bins=None, bin_err_mode="flux_err"):
        """
        Phase-folds the input light curve and plots it centered in the given epoch
        @param id: the candidate name
        @param axs: the plot axis to be drawn
        @param lc: the lightkurve object containing the data
        @param period: the period for the phase-folding
        @param epoch: the epoch to center the fold
        @param depth: the transit depth
        @param duration: the transit duration
        @param range: the range to be used from the midtransit time in half-duration units.
        @param bins: the number of bins
        @params bin_err_mode: either 'bin' or 'flux_err' for flux_err std.
        @return: the drawn axis and the computed bins
        """
        time, folded_y, folded_y_err, bin_centers, bin_means, bin_stds, bin_width, half_duration_phase = (
            Watson.compute_phased_values(lc, period, epoch, duration, range=range, bins=bins,
                                         bin_err_mode=bin_err_mode))
        axs.scatter(time, folded_y, 2, color="blue", alpha=0.1)
        if bins is not None and len(folded_y) > bins:
            axs.errorbar(bin_centers, bin_means, yerr=bin_stds / 2, xerr=bin_width / 2, marker='o', markersize=2,
                         color='darkorange', alpha=1, linestyle='none')
        model_time, model_flux = Watson.get_transit_model(half_duration_phase * 2, 0.5,
                                                          (0.5 - half_duration_phase * range, 0.5 + half_duration_phase * range),
                                                          depth, period, rp_rstar, a_rstar, 2 * len(time))
        snr = Watson.compute_snr(lc.time.value, lc.flux.value, duration, period, epoch)
        snr = snr if snr > 0 else 0.001
        axs.plot(model_time, model_flux, color="red")
        axs.set_xlabel("Time (d)")
        axs.set_ylabel("Flux norm.")
        if len(folded_y) > 0 and np.any(~np.isnan(folded_y)):
            axs.set_ylim(np.nanmin(folded_y), np.nanmax(folded_y))
        #axs.set_ylim([1 - 3 * depth, 1 + 3 * depth])
        logging.info("Processed phase-folded plot for P=%.2f and T0=%.2f", period, epoch)
        return axs, bin_centers, bin_means, bin_stds, snr

    @staticmethod
    #TODO build model from selected transit_template
    def get_transit_model(duration, t0, start_end, depth, period, rp_to_rstar, a_to_rstar, model_len=10000):
        """Generate a BATMAN transit model scaled to the given parameters.

        Parameters
        ----------
        duration : float
            Transit duration (units must match start_end).
        t0 : float
            Mid-transit time.
        start_end : tuple of (float, float)
            Start and end time for the model output range.
        depth : float
            Transit depth.
        period : float
            Orbital period in days.
        rp_to_rstar : float
            Planet-to-star radius ratio.
        a_to_rstar : float
            Semi-major axis in stellar radii.
        model_len : int
            Number of model time points.

        Returns
        -------
        tuple of (ndarray, ndarray)
            Model time array and model flux array.
        """
        t = np.linspace(-6, 6, model_len)
        ma = batman.TransitParams()
        ma.t0 = 0  # time of inferior conjunction
        ma.per = 365  # orbital period, use Earth as a reference
        ma.rp = rp_to_rstar  # planet radius (in units of stellar radii)
        ma.a = a_to_rstar  # semi-major axis (in units of stellar radii)
        ma.inc = 90  # orbital inclination (in degrees)
        ma.ecc = 0  # eccentricity
        ma.w = 0  # longitude of periastron (in degrees)
        ma.u = [0.4804, 0.1867]  # limb darkening coefficients
        ma.limb_dark = "quadratic"  # limb darkening model
        m = batman.TransitModel(ma, t)  # initializes model
        model = m.light_curve(ma)  # calculates light curve
        model_intransit = np.argwhere(model < 1)[:, 0]
        model_time = np.linspace(start_end[0], start_end[1], len(model))
        in_transit_indexes = np.where((model_time > t0 - duration / 2) & (model_time < t0 + duration / 2))[0]
        model_time_in_transit = model_time[in_transit_indexes]
        scaled_intransit = np.interp(
            np.linspace(model_time_in_transit[0], model_time_in_transit[-1], len(in_transit_indexes)),
            model_time[model_intransit], model[model_intransit])
        model = np.full((model_len), 1.0)
        model[in_transit_indexes] = scaled_intransit
        model[model < 1] = 1 - ((1 - model[model < 1]) * depth / (1 - np.min(model)))
        return model_time, model

    FOV_PIXELS_DETREND_WINDOW_DAYS = 1.0
    FOV_PIXELS_MAX_POINTS = 700

    @staticmethod
    def __remove_common_modes(flux, valid_pixels, modes):
        """Subtracts from every pixel the projection on the main modes that the pixels share (flux is T x pixels)."""
        columns = np.flatnonzero(valid_pixels)
        if modes <= 0 or len(columns) <= modes:
            return flux
        filled = np.where(np.isfinite(flux[:, columns]), flux[:, columns], 0.0)
        # The matrix is small. With the threads of the BLAS library that are left free (all the cores) the
        # decomposition took 1.7 s on a busy machine and takes 8 ms with one thread: the threads wait for one another.
        try:
            from threadpoolctl import threadpool_limits
            one_thread = threadpool_limits(limits=1, user_api="blas")
        except ImportError:
            one_thread = contextlib.nullcontext()
        with one_thread:
            u, singular, vt = np.linalg.svd(filled, full_matrices=False)
        modes = min(modes, len(singular))
        flux = flux.copy()
        flux[:, columns] = flux[:, columns] - (u[:, :modes] * singular[:modes]) @ vt[:modes]
        return flux

    @staticmethod
    def detrend_pixel_cube(time, cube, window_days=FOV_PIXELS_DETREND_WINDOW_DAYS, common_modes=2):
        """Removes from the light curve of every pixel what all the pixels share and then its own slow trend.

        The scattered light of a sector is a ramp at the border of every orbit that adds to the flux of every pixel,
        with an amplitude that changes across the field. The main common modes of all the pixels (a singular value
        decomposition of the cube: the star is in a handful of pixels, the rest is sky) are subtracted from each
        pixel with its own amplitude. What is left of the trend of a pixel is the median of its flux in bins of a
        quarter of the window, joined by straight lines, which is subtracted too. A transit (hours) does not move the median
        of a bin of several hours. It costs a few ms for the whole cube; a biweight on every pixel, one by one, takes
        seconds to tens of seconds.

        Parameters
        ----------
        time : ndarray
            Times in days, shape (T,).
        cube : ndarray
            Flux of every pixel, shape (T, rows, columns).
        window_days : float
            Time scale of the trend.
        common_modes : int
            Number of common modes removed from every pixel.

        Returns
        -------
        ndarray
            The flux that remains, in the units of the cube and around zero, shape (T, rows, columns). Pixels with no
            valid data are NaN.
        """
        time = np.asarray(time, dtype=float)
        n_time, rows, columns = cube.shape
        flux = np.asarray(cube, dtype=float).reshape(n_time, rows * columns)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            flux = flux - np.nanmedian(flux, axis=0)
            valid_pixels = np.isfinite(flux).any(axis=0)
            flux = Watson.__remove_common_modes(flux, valid_pixels, common_modes)
            width = window_days / 4.0
            first = np.nanmin(time)
            bin_index = np.floor((time - first) / width).astype(int)
            bin_medians = pd.DataFrame(flux).groupby(bin_index).median()
        centres = first + (bin_medians.index.values + 0.5) * width
        values = bin_medians.values
        trend = np.full_like(flux, np.nan)
        for pixel in np.flatnonzero(valid_pixels):
            good = np.isfinite(values[:, pixel])
            if good.sum() >= 2:
                trend[:, pixel] = np.interp(time, centres[good], values[good, pixel])
        return (flux - trend).reshape(n_time, rows, columns)

    @staticmethod
    def clip_and_bin_pixel_cube(time, cube, max_points=FOV_PIXELS_MAX_POINTS, upper_sigma=5):
        """Clips the outliers of every pixel and averages the cadences in bins, so that at most max_points are drawn.

        Only upwards outliers (cosmic rays, flares of a neighbour) are clipped, at upper_sigma times the median
        absolute deviation. Nothing is clipped downwards: the dips that this figure is for, an eclipse in a pixel
        next to the target, can be tens of sigma deep in a faint pixel and would be taken for outliers.

        Returns
        -------
        tuple
            The times of the bins (B,) and the flux of every pixel in them (B, rows, columns).
        """
        n_time, rows, columns = cube.shape
        flux = np.array(cube, dtype=float).reshape(n_time, rows * columns)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            median = np.nanmedian(flux, axis=0)
            sigma = 1.4826 * np.nanmedian(np.abs(flux - median), axis=0)
            flux[(flux - median) > upper_sigma * sigma] = np.nan
            per_bin = int(np.ceil(n_time / max_points))
            if per_bin > 1:
                padding = (-n_time) % per_bin
                flux = np.vstack([flux, np.full((padding, flux.shape[1]), np.nan)])
                times = np.concatenate([np.asarray(time, dtype=float), np.full(padding, np.nan)])
                flux = np.nanmean(flux.reshape(-1, per_bin, flux.shape[1]), axis=1)
                time = np.nanmean(times.reshape(-1, per_bin), axis=1)
        return np.asarray(time, dtype=float), flux.reshape(len(time), rows, columns)

    @staticmethod
    def fov_pixel_limits(values, low_percentile=0.5, high_percentile=99.5, margin=0.15):
        """Vertical limits for the curve of a pixel: where most of its points are, not where the most extreme one is.

        The ramps at the border of every orbit leave a few isolated points far from the rest, and an axis that has to
        reach them squeezes the whole curve into a line. The percentiles leave out the 1 % of the points that is
        farthest away, so a dip that lasts a few bins (a transit, the eclipse of a neighbour) is inside.

        Returns
        -------
        tuple or None
            The (lower, upper) limits, or None if the pixel has no finite value.
        """
        values = np.asarray(values, dtype=float)
        values = values[np.isfinite(values)]
        if len(values) == 0:
            return None
        low, high = np.percentile(values, [low_percentile, high_percentile])
        pad = margin * (high - low) if high > low else max(abs(high), 1.0) * 1e-3
        return low - pad, high + pad

    @staticmethod
    def plot_tpf(tpf, sector, aperture, dir):
        """Plot the light curve of every TPF pixel with the aperture mask and save it to file.

        The curves are detrended (every pixel over its own trend) and drawn averaged in bins, so that the dips
        stand out and the figure does not take seconds more for every extra thousand cadences. If anything fails
        the figure is made as lightkurve draws it.

        Parameters
        ----------
        tpf : TargetPixelFile
            Target pixel file.
        sector : int
            Sector number for labeling.
        aperture : ndarray
            Boolean aperture mask.
        dir : str
            Output directory.
        """
        logging.info("Plotting FOV curves for sector %.0f", sector)
        if not os.path.exists(dir):
            os.mkdir(dir)
        path = dir + "/fov_Flux_pixels[" + str(sector) + "].png"
        try:
            Watson.__plot_detrended_pixels(tpf, aperture, path, sector)
        except Exception:
            logging.exception("The detrended FOV curves could not be drawn. Drawing them as they are")
            plt.close("all")
            tpf.plot_pixels(aperture_mask=aperture)
            plt.savefig(path)
        plt.close("all")

    @staticmethod
    def fov_edge_mask(times, gap_days=0.5, edge_days=1.0):
        """The times that are within edge_days of the start or the end of a stretch of continuous data.

        The scattered light of a sector is strongest in the first days after every gap (the border of an orbit), and
        the trend of a pixel does not follow it there: what is left would look like a dip in every pixel. Those
        times are drawn but not counted as dips.
        """
        times = np.asarray(times, dtype=float)
        edge = np.zeros(len(times), dtype=bool)
        if len(times) == 0:
            return edge
        finite = np.flatnonzero(np.isfinite(times))
        if len(finite) == 0:
            return edge
        starts = [finite[0]] + [finite[i + 1] for i in range(len(finite) - 1)
                                if times[finite[i + 1]] - times[finite[i]] > gap_days]
        ends = [finite[i] for i in range(len(finite) - 1)
                if times[finite[i + 1]] - times[finite[i]] > gap_days] + [finite[-1]]
        for start in starts:
            edge |= (times >= times[start]) & (times <= times[start] + edge_days)
        for end in ends:
            edge |= (times <= times[end]) & (times >= times[end] - edge_days)
        return edge

    @staticmethod
    def fov_common_glitches(z, sigma=4.0, fraction=0.3):
        """The bins in which a large part of the pixels is off at the same time.

        A dip of a star that is in a few pixels does not move most of the field. When most of it moves at once it is
        the telescope (a momentum dump, a jump of the pointing, a spike of scattered light) and not a star.

        Parameters
        ----------
        z : ndarray
            The curves in units of the noise of every pixel, shape (B, rows, columns).
        """
        z = np.asarray(z, dtype=float)
        flat = z.reshape(z.shape[0], -1)
        valid = np.isfinite(flat)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            off = (np.abs(np.where(valid, flat, 0.0)) > sigma) & valid
            share = off.sum(axis=1) / np.maximum(valid.sum(axis=1), 1)
        return share > fraction

    @staticmethod
    def pixel_noise_scores(curves):
        """The curves of the pixels in units of the noise of every pixel (median absolute deviation), around zero.

        Parameters
        ----------
        curves : ndarray
            The binned flux of every pixel, shape (B, rows, columns).

        Returns
        -------
        ndarray
            The same shape. Pixels without data, or with no scatter at all, are NaN.
        """
        n_bins, rows, columns = curves.shape
        flux = np.asarray(curves, dtype=float).reshape(n_bins, rows * columns)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            median = np.nanmedian(flux, axis=0)
            noise = 1.4826 * np.nanmedian(np.abs(flux - median), axis=0)
            noise = np.where(noise > 0, noise, np.nan)
            z = (flux - median) / noise
        return z.reshape(n_bins, rows, columns)

    @staticmethod
    def __plot_detrended_pixels(tpf, aperture, path, sector=None):
        time = np.asarray(tpf.time.value, dtype=float)
        cube = np.asarray(tpf.flux.value, dtype=float)
        finite_time = np.isfinite(time)
        time, cube = time[finite_time], cube[finite_time]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            level = np.nanmedian(cube, axis=0)
        detrended = Watson.detrend_pixel_cube(time, cube)
        times, curves = Watson.clip_and_bin_pixel_cube(time, detrended)
        rows, columns = curves.shape[1], curves.shape[2]
        bin_minutes = (np.nanmedian(np.diff(times)) * 24 * 60) if len(times) > 1 else float("nan")
        z = Watson.pixel_noise_scores(curves)
        edge = Watson.fov_edge_mask(times) | Watson.fov_common_glitches(z)
        mask = np.asarray(tpf._parse_aperture_mask(aperture))
        low_z, high_z, dip_sigma = -7.0, 5.0, -3.0
        figure = plt.figure(figsize=(16, 8.6))
        grid = figure.add_gridspec(1, 2, width_ratios=[2.15, 1], left=0.045, right=0.975, top=0.9, bottom=0.07,
                                   wspace=0.12)
        panel = figure.add_subplot(grid[0])
        side = grid[1].subgridspec(2, 1, height_ratios=[1.25, 1], hspace=0.2)
        # the tint of every panel is how much light the pixel gets, so that the star is seen in the grid
        brightness = np.log10(np.clip(level, 1e-3, None))
        finite_levels = brightness[np.isfinite(brightness)]
        low_level, high_level = (np.percentile(finite_levels, [5, 99.5]) if len(finite_levels) else (0.0, 1.0))
        tint = matplotlib.colormaps["Blues"]
        # One axes holds the whole grid: pixel (row, column) is the square [column, column + 1] x [row, row + 1]
        # and its curve is drawn inside it. 169 axes of their own cost seconds to create, this costs milliseconds.
        gap = 0.04
        inner = 1 - 2 * gap
        n_bins = len(times)
        flat_z = z.reshape(n_bins, rows * columns)
        has_data = np.isfinite(flat_z)
        pixel_has_data = has_data.any(axis=0)
        row_of, column_of = (index.reshape(-1) for index in np.mgrid[0:rows, 0:columns])
        t_first, t_last = np.nanmin(times), np.nanmax(times)
        u = (times - t_first) / max(t_last - t_first, 1e-9)
        px = column_of[None, :] + gap + inner * u[:, None]
        scale = (flat_z.clip(low_z, high_z) - low_z) / (high_z - low_z)
        py = row_of[None, :] + gap + inner * scale
        is_edge = edge[:, None]
        dips = (flat_z < dip_sigma) & ~is_edge & has_data
        below = (flat_z < low_z) & ~is_edge & has_data
        dark = has_data & ~dips & ~is_edge
        grey = has_data & is_edge
        panel.add_collection(PatchCollection(
            [matplotlib.patches.Rectangle((column_of[p], row_of[p]), 1, 1) for p in np.flatnonzero(pixel_has_data)],
            facecolors=[tint(0.03 + 0.42 * np.clip((brightness.reshape(-1)[p] - low_level)
                                                    / max(high_level - low_level, 1e-9), 0, 1))
                        for p in np.flatnonzero(pixel_has_data)],
            edgecolors="0.5", linewidths=0.5, zorder=1))
        zero = row_of + gap + inner * (0 - low_z) / (high_z - low_z)
        panel.add_collection(LineCollection(
            [[(column_of[p] + gap, zero[p]), (column_of[p] + 1 - gap, zero[p])] for p in np.flatnonzero(pixel_has_data)],
            colors="0.55", linewidths=0.4, zorder=2))
        panel.plot(px[grey], py[grey], ".", color="0.72", ms=1.3, lw=0, zorder=3, rasterized=True)
        panel.plot(px[dark], py[dark], ".", color="0.2", ms=1.3, lw=0, zorder=4, rasterized=True)
        panel.plot(px[dips & ~below], py[dips & ~below], ".", color="crimson", ms=2.6, lw=0, zorder=5, rasterized=True)
        triangles_y = np.broadcast_to(row_of[None, :] + gap + inner * 0.7 / (high_z - low_z), px.shape)
        panel.plot(px[below], triangles_y[below], "v", color="crimson", ms=2.6, lw=0, zorder=5, rasterized=True)
        in_aperture = mask.reshape(-1)
        panel.add_collection(PatchCollection(
            [matplotlib.patches.Rectangle((column_of[p], row_of[p]), 1, 1)
             for p in np.flatnonzero(in_aperture & pixel_has_data)],
            facecolors="none", edgecolors="red", linewidths=2.2, zorder=6))
        panel.set_xlim(0, columns)
        panel.set_ylim(0, rows)
        panel.set_xticks([0.5, columns - 0.5])
        panel.set_xticklabels([f"{tpf.column}", f"{tpf.column + columns - 1}"], fontsize=7)
        panel.set_yticks([0.5, rows - 0.5])
        panel.set_yticklabels([f"{tpf.row}", f"{tpf.row + rows - 1}"], fontsize=7)
        panel.tick_params(length=0)
        panel.set_xlabel("Time across every panel / Column (pixel)", fontsize=8)
        panel.set_ylabel("Row (pixel)", fontsize=8)
        for spine in panel.spines.values():
            spine.set_visible(False)
        extent = (tpf.column - 0.5, tpf.column + columns - 0.5, tpf.row - 0.5, tpf.row + rows - 0.5)
        axis = figure.add_subplot(side[0])
        image = axis.imshow(brightness, origin="lower", extent=extent, cmap="Blues", interpolation="nearest")
        for row, column in zip(*np.nonzero(mask)):
            axis.add_patch(matplotlib.patches.Rectangle((tpf.column + column - 0.5, tpf.row + row - 0.5), 1, 1,
                                                        fill=False, edgecolor="red", lw=1.6))
        axis.set_title("Light of every pixel", fontsize=11)
        axis.set_xlabel("Column (pixel)", fontsize=8)
        axis.set_ylabel("Row (pixel)", fontsize=8)
        axis.tick_params(labelsize=7)
        colorbar = figure.colorbar(image, ax=axis, fraction=0.046, pad=0.03)
        colorbar.set_label("log10 flux (e-/s)", fontsize=8)
        colorbar.ax.tick_params(labelsize=7)
        legend = figure.add_subplot(side[1])
        legend.axis("off")
        legend.set_xlim(0, 1)
        legend.set_ylim(0, 1)
        legend.text(0, 0.98, "How to read the curves", fontsize=10, weight="bold", va="top")
        legend.text(0, 0.9, "Every panel is one pixel, minus the background and its own trend,\n"
                            "in units of its own noise (bins of {0:.0f} min, trend of {1:.1f} d).".format(
                                bin_minutes, Watson.FOV_PIXELS_DETREND_WINDOW_DAYS), fontsize=8.5, va="top")
        entries = (("o", "0.2", 4, "the data"),
                   ("o", "crimson", 5, "below {0:.0f} sigma".format(-dip_sigma)),
                   ("v", "crimson", 5, "far below the scale"),
                   ("o", "0.72", 4, "first and last day of every orbit, and the instants when most of the field\n"
                                    "moves at once: not counted"),
                   ("s", "red", 7, "aperture (red frame in the maps)"))
        y = 0.68
        for marker, colour, size, text in entries:
            legend.plot([0.03], [y], marker=marker, color=colour, ms=size, lw=0, markerfacecolor=colour if marker != "s" else "none")
            legend.text(0.08, y, text, fontsize=8.5, va="center")
            y -= 0.14 if "\n" in text else 0.1
        figure.suptitle("{0}{1}: light curve of every pixel".format(
            tpf.targetid, f", sector {sector}" if sector is not None else ""), fontsize=11)
        figure.savefig(path, dpi=110)

    @staticmethod
    def compute_pixels_curves(tpf):
        """Extract per-pixel light curves from a TPF.

        Parameters
        ----------
        tpf : TargetPixelFile
            Target pixel file.
        """
        masks = np.zeros(
            (tpf.shape[1] * tpf.shape[2], tpf.shape[1], tpf.shape[2]),
            dtype="bool",
        )
        for i in range(tpf.shape[1] * tpf.shape[2]):
            masks[i][np.unravel_index(i, (tpf.shape[1], tpf.shape[2]))] = True
        pixel_list = []
        for j in range(tpf.shape[1] * tpf.shape[2]):
            lc = tpf.to_lightcurve(aperture_mask=masks[j])
            lc = lc.remove_outliers(sigma_upper=3, sigma_lower=float('inf'))
            if len(lc.remove_nans().flux) == 0:
                pixel_list.append(None)
            else:
                pixel_list.append(lc)

    @staticmethod
    def vetting_field_of_view_single(fov_process_input: FovProcessInput):
        """
        Plots FOV for one sector data. To be called by a multiprocessing queue.
        :param fov_process_input: wrapper for the sector data
        """
        try:
            tpf = fov_process_input.tpf_source.download(cutout_size=(CUTOUT_SIZE, CUTOUT_SIZE))
            row = tpf.row
            column = tpf.column
            plt.close()
            aperture = Watson.get_aperture_for_sector(fov_process_input.apertures, tpf.sector)
            aperture_boolean = ApertureExtractor.from_pixels_to_boolean_mask(aperture, column, row, tpf.shape[2],
                                                                             tpf.shape[1])
            Watson.plot_tpf(tpf, tpf.sector, aperture_boolean, fov_process_input.save_dir)
            triceratops_target = target(fov_process_input.tic, [tpf.sector], mission=fov_process_input.mission,
                                        ra=fov_process_input.ra, dec=fov_process_input.dec)
            triceratops_target.plot_field(tpf.sector, save=True, fname=f'{fov_process_input.save_dir}/fov_sector_{tpf.sector}', ap_pixels=aperture)
        except SystemExit:
            logging.exception("Field Of View generation tried to exit.")
        except Exception as e:
            logging.exception("Exception found when generating Field Of View plots")

    @staticmethod
    def vetting_field_of_view(indir, mission, tic, cadence, ra, dec, sectors, source, apertures,
                              cpus=multiprocessing.cpu_count() - 1):
        """
        Runs TPFPlotter to get field of view data.
        :param indir: the data source directory
        :param mission: the mission of the target
        :param tic: the target id
        :param cadence: the exposure time between measurements in seconds
        :param ra: the right ascension of the target
        :param dec: the declination of the target
        :param sectors: the sectors where the target was observed
        :param source: the source where the aperture was generated [tpf, tesscut]
        :param apertures: a dict mapping sectors to boolean apertures
        :param cpus: cores to be used
        :return: the directory where resulting data is stored
        """
        cpus = 1
        try:
            sectors = [sectors] if isinstance(sectors, int) else sectors
            sectors_search = None if sectors is not None and len(sectors) == 0 else sectors
            logging.info("Preparing target pixel files for field of view plots")
            if mission != "TESS":
                return
            target_title = "TIC " + str(tic)
            #TODO use retrieval method depending on source parameter
            cadence = 121
            if cadence > 120:
                tpf_source = lightkurve.search_tesscut(target_title, sector=sectors_search)
                if tpf_source is None or len(tpf_source) == 0:
                    ra_str = str(ra)
                    dec_str = "+" + str(dec) if dec >= 0 else str(dec)
                    coords_str = ra_str + " " + dec_str
                    tpf_source = lightkurve.search_tesscut(coords_str, sector=sectors_search)
                    target_title = "RA={:.4f},DEC={:.4f}".format(ra, dec)
            else:
                tpf_source = lightkurve.search_targetpixelfile(target_title, sector=sectors_search,
                                                               author=lcbuilder.constants.SPOC_AUTHOR,
                                                               cadence=cadence)
            save_dir = indir
            if not os.path.exists(save_dir):
                os.makedirs(save_dir)
            fov_process_inputs = []
            for i in range(0, len(tpf_source)):
                fov_process_inputs.append(FovProcessInput(save_dir, mission, tic, cadence, ra, dec, sectors, source,
                                                          apertures, tpf_source[i], target_title))
            with multiprocessing.Pool(processes=cpus, initializer=_one_blas_thread_per_worker) as pool:
                pool.map(Watson.vetting_field_of_view_single, fov_process_inputs)
            return save_dir
        except SystemExit:
            logging.exception("Field Of View generation tried to exit.")
        except Exception as e:
            logging.exception("Exception found when generating Field Of View plots")

    @staticmethod
    def compute_kepler_dv_stats(data_dir, id, lc_file, period, t0, duration, depth, star_df, transits_mask=None, cpus=1,
                                seeds=5):
        """
        The bootstrap FAP and the temperature and albedo statistics as the Kepler DR25 Data Validation measured them, the mean
        of several random fillings of the gaps. The value of every one is written to ``kepler_dv_stats.csv``.
        :param data_dir: the directory to write to
        :param id: the target star id
        :param lc_file: the file containing the curve (PDCSAP flux, time in BKJD)
        :param period: the period of the candidate in days
        :param t0: the epoch in days (BKJD)
        :param duration: the duration of the transit in minutes
        :param depth: the depth of the transit in ppts
        :param star_df: the dataframe of the star file
        :param transits_mask: array with shape [{P:period, T0:t0, D:d}, ...] of the other signals of the star
        :param cpus: number of cpus to be used
        :param seeds: number of random fillings
        :return: a dict with bootstrap_fap, temp_stat and albedo_stat, or None when the data are not Kepler long cadence or the
        computation fails, with a warning
        """
        try:
            from watson import kepler_dv_stats
            lc_df = pd.read_csv(lc_file)
            _, mission_prefix, _ = MissionDataPreparer.parse_object_id(id)
            if not kepler_dv_stats.is_kepler_long_cadence(mission_prefix, lc_df['time']):
                logging.warning("dv_stats_mode='kepler' needs Kepler long-cadence data: using the statistics of WATSON")
                return None
            star = star_df.iloc[0]
            error = lambda key: np.nanmax([np.abs(star.get(key + '_lerr', np.nan)), np.abs(star.get(key + '_uerr', np.nan)), 0])
            rows = kepler_dv_stats.kepler_dv_statistics(
                lc_df['time'].to_numpy(), lc_df['flux'].to_numpy(), period, t0, duration / 60 / 24, depth * 1000,
                dict(teff=star['Teff_star'], teff_err=error('Teff_star'), radius=star['R_star'], radius_err=error('R_star'),
                     mass=star['M_star'], logg_err=star.get('logg_err')),
                [(mask['P'], mask['T0'], mask['D'] / 60 / 24) for mask in transits_mask or []], seeds, cpus or 1)
            stats_df = pd.DataFrame(rows)
            stats_df.to_csv(data_dir + '/kepler_dv_stats.csv', index=False)
            return stats_df[['bootstrap_fap', 'temp_stat', 'albedo_stat']].mean().to_dict()
        except Exception:
            logging.exception("The Kepler DV statistics failed: using the statistics of WATSON")
            return None

    @staticmethod
    def compute_bootstrap_fap(time, flux, period, duration, star_info, flux_err=None, bootstrap_scenarios=100):
        """Compute bootstrap false alarm probability by resampling.

        Parameters
        ----------
        time : array-like
            Time array.
        flux : array-like
            Flux array.
        period : float
            Orbital period in days.
        duration : float
            Transit duration in days.
        star_info : StarInfo
            Stellar parameters object.
        flux_err : array-like or None
            Flux error array. Estimated from flux scatter if None.
        bootstrap_scenarios : int
            Number of bootstrap iterations.

        Returns
        -------
        float
            Bootstrap false alarm probability.
        """
        logging.info("Computing bootstrap FAP")
        flux_err = flux_err if flux_err is not None else np.full(len(flux), np.nanstd(flux))
        period_grid, oversampling = LcbuilderHelper.calculate_period_grid(time, 5 * period / 6, period * 1.15, 1, star_info, 1)
        duration_grid = np.linspace(duration / 2, duration * 1.5, num=10)
        # the candidate itself, not only the trial period closest to it
        period_grid = np.sort(np.append(period_grid, period))
        min_period = np.nanmin(period_grid)
        if np.nanmax(duration_grid) >= min_period:
            duration_grid = np.linspace(min_period / 4, 2 * min_period / 3, num=10)
        if np.all(np.isnan(flux_err)):
            flux_err = None
        bls = BoxLeastSquares(time, flux, flux_err)
        result = bls.power(period_grid, duration_grid)
        power = result.power / np.nanmedian(result.power)
        diff = np.abs(period_grid - period)
        period_index = np.argmin(diff)
        signal_power = power[period_index]
        bootstrap_max_powers = []
        indices = np.arange(len(flux))
        for i in range(bootstrap_scenarios):
            logging.info(f"Computing bootstrap FAP scenario no {i}")
            # Only the flux is resampled: with the times resampled too, every scenario would keep the transits
            bootstrap_indices = np.random.choice(indices, size=len(flux), replace=True)
            err = None if flux_err is None else flux_err[bootstrap_indices]
            bls = BoxLeastSquares(time, flux[bootstrap_indices], err)
            result = bls.power(period_grid, duration_grid)
            power = result.power / np.nanmedian(result.power)
            bootstrap_max_powers.append(np.nanmax(power))
        bootstrap_max_powers = np.array(bootstrap_max_powers)
        fap_bootstrap = np.sum(bootstrap_max_powers >= signal_power) / bootstrap_scenarios
        return fap_bootstrap

    @staticmethod
    def _extract_allesfitter_depth(results_dir):
        csv_path = os.path.join(results_dir, "results", "ns_derived_table.csv")
        df = pd.read_csv(csv_path)
        depth_row = df[df["#property"].str.contains(r"depth \(dil.\)")].iloc[0]
        depth = depth_row["value"]
        depth_err_low = depth_row["lower_error"]
        depth_err_up = depth_row["upper_error"]
        depth_err = (depth_err_low + depth_err_up) / 2
        return depth, depth_err

    @staticmethod
    def _extract_allesfitter_occultation_depth(results_dir):
        csv_path = os.path.join(results_dir, "results", "ns_derived_table.csv")
        df = pd.read_csv(csv_path)
        occ_rows = df[df["#property"].str.contains(r"Occultation depth \(dil.\)")]
        if len(occ_rows) == 0:
            raise KeyError("Occultation depth not found in ns_derived_table.csv")
        occ_row = occ_rows.iloc[0]
        depth = occ_row["value"]
        depth_err_low = occ_row["lower_error"]
        depth_err_up = occ_row["upper_error"]
        depth_err = (depth_err_low + depth_err_up) / 2
        return depth, depth_err

    @staticmethod
    def _extract_bayesian_odd_even_metrics(odd_fit_dir, even_fit_dir):
        D_odd, sigma_odd = Watson._extract_allesfitter_depth(odd_fit_dir)
        D_even, sigma_even = Watson._extract_allesfitter_depth(even_fit_dir)
        diff = abs(D_odd - D_even)
        sigma = diff / np.sqrt(sigma_odd ** 2 + sigma_even ** 2)
        return diff, sigma

    @staticmethod
    def _plot_odd_even_comparison(data_dir, main_fit_dir, odd_fit_dir, even_fit_dir):
        D_main, s_main = Watson._extract_allesfitter_depth(main_fit_dir)
        D_odd, s_odd = Watson._extract_allesfitter_depth(odd_fit_dir)
        D_even, s_even = Watson._extract_allesfitter_depth(even_fit_dir)
        diff = abs(D_odd - D_even)
        s_diff = np.sqrt(s_odd ** 2 + s_even ** 2)
        sigma = diff / s_diff
        fig, ax = plt.subplots(1, 1, figsize=(5, 6), constrained_layout=True)
        labels = ["Main", "Odd", "Even", "|Odd \u2212 Even|"]
        depths = [D_main, D_odd, D_even, diff]
        errors = [s_main, s_odd, s_even, s_diff]
        sigma_color = "green" if sigma < 1 else ("orange" if sigma < 3 else "red")
        colors = ["gray", "red", "blue", sigma_color]
        x_positions = [0, 1, 2, 3]
        for x, label, d, e, c in zip(x_positions, labels, depths, errors, colors):
            ax.errorbar(x, d, yerr=e, fmt="o", color=c, capsize=5, markersize=8)
        ax.axhline(y=0, color="black", alpha=0.2)
        ax.set_xticks(x_positions)
        ax.set_xticklabels(labels)
        ax.set_ylabel("Transit depth (ppt)")
        ax.set_xlabel("Fitted transit signal")
        fig.suptitle(f"Odd/Even Depth Comparison (\u03c3 = {sigma:.2f})", fontsize=14)
        fig.savefig(data_dir + "/odd_even_bayesian_comparison.png", dpi=150)
        plt.close(fig)


def _one_blas_thread_per_worker(*_):
    """
    Pool initializer: the BLAS library of the process works with one thread. A pool is the parallelism, and with the
    threads free every worker starts one per core and they wait for one another (a decomposition of 1200 x 169 took
    1.7 s instead of 8 ms). Without threadpoolctl it does nothing.
    """
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        return
    threadpool_limits(limits=1, user_api="blas")  # no ``with``: it stays for the life of the worker


_SCENARIO_INPUTS = None


def _validate_scenario_in_worker(index, threads):
    """Validates one scenario in a forked process: new random numbers and its share of the numba threads."""
    import random
    random.seed()
    np.random.seed()
    _one_blas_thread_per_worker()
    try:
        import numba
        numba.set_num_threads(max(1, min(threads, numba.config.NUMBA_NUM_THREADS)))
    except Exception:
        logging.exception("The number of threads of the scenario could not be set")
    return TriceratopsThreadValidator.validate(_SCENARIO_INPUTS[index])


class TriceratopsThreadValidator:
    """
    Used to run a single scenario validation with TRICERATOPS
    """
    def __init__(self) -> None:
        """Initialize a TRICERATOPS thread validator."""
        super().__init__()

    @staticmethod
    def validate(input):
        """
        Computes the input scenario FPP and NFPP. In addition, FPP2 and FPP3+, from the probability boost proposed in
        Lissauer et al. (2012) eq. 8 and 9 for systems where one or more planets have already been confirmed, are also
        provided just in case they are useful so they don't need to be manually calculated

        :param input: ValidatorInput
        :return: the FPP values, the probabilities dataframe and additional target values
        """
        #input.target.calc_depths(tdepth=input.depth, all_ap_pixels=input.apertures)
        input.target.stars.loc[0, 'plx'] = 0
        calc_probs_kwargs = {
            'time': input.time,
            'flux_0': input.flux,
            'flux_err_0': input.sigma,
            'P_orb': float(input.period),
            'contrast_curve_file': input.contrast_curve,
            'parallel': True,
        }
        if input.external_lc_files is not None or input.filt_lcs is not None:
            calc_probs_kwargs.update(external_lc_files=input.external_lc_files, filt_lcs=input.filt_lcs)
        input.target.calc_probs(**calc_probs_kwargs)
        indexes = list(input.target.probs.index)
        if input.ignore_ebs:
            """ 
            TP No unresolved companion. Transiting planet with Porb around target star. (i, Rp)
            EB No unresolved companion. Eclipsing binary with Porb around target star. (i, qshort)
            EBx2P No unresolved companion. Eclipsing binary with 2 × Porb around target star. (i, qshort)
            PTP Unresolved bound companion. Transiting planet with Porb around primary star. (i, Rp, qlong)
            PEB Unresolved bound companion. Eclipsing binary with Porb around primary star. (i, qshort, qlong)
            PEBx2P Unresolved bound companion. Eclipsing binary with 2 × Porb around primary star. (i, qshort, qlong)
            STP Unresolved bound companion. Transiting planet with Porb around secondary star. (i, Rp, qlong)
            SEB Unresolved bound companion. Eclipsing binary with Porb around secondary star. (i, qshort, qlong)
            SEBx2P Unresolved bound companion. Eclipsing binary with 2 × Porb around secondary star. (i, qshort, qlong)
            DTP Unresolved background star. Transiting planet with Porb around target star. (i, Rp, simulated star)
            DEB Unresolved background star. Eclipsing binary with Porb around target star. (i, qshort, simulated star)
            DEBx2P Unresolved background star. Eclipsing binary with 2 × Porb around target star. (i, qshort, simulated star)
            BTP Unresolved background star. Transiting planet with Porb around background star. (i, Rp, simulated star)
            BEB Unresolved background star. Eclipsing binary with Porb around background star. (i, qshort, simulated star)
            BEBx2P Unresolved background star. Eclipsing binary with 2 × Porb around background star. (i, qshort, simulated star)
            NTP No unresolved companion. Transiting planet with Porb around nearby star. (i, Rp)
            NEB No unresolved companion. Eclipsing binary with Porb around nearby star. (i, qshort)
            NEBx2P No unresolved companion. Eclipsing binary with 2 × Porb around nearby star. (i, qshort)
            """
            indexes = input.target.probs.loc[~input.target.probs['scenario'].str.contains('EB', na=False)].index
            for index, row in input.target.probs.iloc[~indexes].iterrows():
                logging.info(f"Ignore EBs is enabled. Ignoring scenario: Star {row['ID']}, scenario {row['scenario']}")
        if input.resolved_companion == 'yes':
            new_indexes = input.target.probs.loc[(~((input.target.probs['scenario'] == 'TP') |
                                                 (input.target.probs['scenario'] == 'EB') |
                                                 (input.target.probs['scenario'] == 'EBx2P'))) & ~((input.target.probs['ID'].isin([int(star) for star in input.bound_stars])) & ((input.target.probs['scenario'] == 'NTP') |
                                                 (input.target.probs['scenario'] == 'NEB') |
                                                 (input.target.probs['scenario'] == 'NEBx2P')))].index
            for index, row in input.target.probs.iloc[~new_indexes].iterrows():
                logging.info(f"Resolved companion is set to `yes`. Ignoring scenario: Star {row['ID']}, scenario {row['scenario']}")
            indexes = list(set(indexes) & set(new_indexes))
        if input.ignore_background_stars:
            new_indexes = input.target.probs.loc[~((input.target.probs['scenario'] == 'DTP') |
                                                 (input.target.probs['scenario'] == 'DEB') |
                                                 (input.target.probs['scenario'] == 'DEBx2P') |
                                                   (input.target.probs['scenario'] == 'BTP') |
                                                   (input.target.probs['scenario'] == 'BEB') |
                                                   (input.target.probs['scenario'] == 'BEBx2P')
                                                   )].index
            for index, row in input.target.probs.iloc[~new_indexes].iterrows():
                logging.info(f"Ignore background stars is enabled: Star {row['ID']}, scenario {row['scenario']}")
            indexes = list(set(indexes) & set(new_indexes))
        #if input.resolved_companion == 'no':
        probs = input.target.probs.loc[indexes]
        star_num = input.target.star_num[indexes]
        u1 = input.target.u1[indexes]
        u2 = input.target.u2[indexes]
        fluxratio_EB = input.target.fluxratio_EB[indexes]
        fluxratio_comp = input.target.fluxratio_comp[indexes]
        probs_sum = probs['prob'].sum()
        probs.loc[:, 'prob'] = probs.loc[:, 'prob'] / probs_sum
        fpp = 1 - probs.loc[(probs['scenario'].str.startswith("TP")) | (probs['scenario'].str.startswith("PTP")) |
                            (probs['scenario'].str.startswith("DTP")), 'prob'].sum()
        nfpp = probs.loc[
            (probs['scenario'].str.startswith("NTP")) | (probs['scenario'].str.startswith("NEB")), 'prob'].sum()
        fpp2 = 1 - 25 * (1 - fpp) / (25 * (1 - fpp) + fpp)
        fpp3 = 1 - 50 * (1 - fpp) / (50 * (1 - fpp) + fpp)
        fpp_system = 1 - probs.loc[(probs['scenario'].str.startswith("TP")) | (probs['scenario'].str.startswith("PTP")) |
                            (probs['scenario'].str.startswith("DTP")) | (probs['scenario'].str.startswith("STP")), 'prob'].sum()
        fpp2_system = 1 - 25 * (1 - fpp_system) / (25 * (1 - fpp_system) + fpp_system)
        fpp3_system = 1 - 50 * (1 - fpp_system) / (50 * (1 - fpp_system) + fpp_system)
        input.target.probs.to_csv(input.save_dir + "/validation_" + str(input.run) + "_scenarios_original.csv", index=False)
        probs.to_csv(input.save_dir + "/validation_" + str(input.run) + "_scenarios.csv", index=False)
        input.target.plot_fits(save=True, fname=input.save_dir + "/scenario_" + str(input.run) + "_fits",
                               time=input.time, flux_0=input.flux, flux_err_0=input.sigma)
        return fpp, nfpp, fpp2, fpp3, fpp_system, fpp2_system, fpp3_system, probs, star_num, u1, u2, fluxratio_EB, fluxratio_comp


class ValidatorInput:
    """
    Wrapper class for input arguments of TriceratopsThreadValidator.
    """
    def __init__(self, save_dir, target, time, flux, sigma, period, depth, apertures, run, contrast_curve,
                  ignore_ebs=False, resolved_companion=None, ignore_background_stars=False,
                  bound_stars=[], external_lc_files=None, filt_lcs=None):
        """Initialize TRICERATOPS validator input.

        Parameters
        ----------
        save_dir : str
            Directory to save results.
        target : triceratops.target
            TRICERATOPS target object.
        time : array-like
            Time array.
        flux : array-like
            Flux array.
        sigma : array-like
            Flux error array.
        period : float
            Orbital period in days.
        depth : float
            Transit depth in ppt.
        apertures : dict
            Aperture masks per sector.
        run : int
            Run index for output file naming.
        contrast_curve : str or None
            Path to contrast curve file.
        ignore_ebs : bool
            If True, exclude EB scenarios.
        resolved_companion : str or None
            ``'yes'``, ``'no'``, or None.
        ignore_background_stars : bool
            If True, exclude background star scenarios.
        bound_stars : list
            List of bound star IDs.
        """
        self.save_dir = save_dir
        self.target = target
        self.time = time
        self.flux = flux
        self.sigma = sigma
        self.period = period
        self.depth = depth
        self.apertures = apertures
        self.run = run
        self.contrast_curve = contrast_curve
        self.ignore_ebs = ignore_ebs
        self.resolved_companion = resolved_companion
        self.ignore_background_stars = ignore_background_stars
        self.bound_stars = bound_stars
        self.external_lc_files = external_lc_files
        self.filt_lcs = filt_lcs
