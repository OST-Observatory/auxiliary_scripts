#! /usr/bin/python
# -*- coding: utf-8 -*-

"""
    Archive light curve, step 2 of 4: classify and group the fetched frames
    (same as ``archive_pipeline/2_classify_and_group.py``).

      * frame types from image statistics (header IMAGETYP is often wrong),
        spectroscopy frames are recognised and excluded,
      * electronic setups (camera, binning, readout, gain, offset,
        temperature) for bias / darks,
      * targets by sky position (several targets per night are normal),
      * camera orientation of sampled lights (archive plate solution when
        available, otherwise local ASTAP) and mount sessions,
      * flat sets with the probability that they belong to a session,
      * reduction units (session x electronic setup) and their masters.

    Output in ``workspace``:
      * ``calibration_groups.ecsv``  one row per frame with all group ids
      * ``calibration_plan.yaml``    units, masters, targets, probabilities;
                                     edit the ``overrides`` block and run
                                     this script again to apply corrections
      * ``missing_calibrations.ecsv`` bias / dark series still to take
      * ``calibration_requests.json`` the same as requests for OST_OCS
                                     (copy to the request folder on the OMS)
      * ``diagnostics/calibration_groups/timeline_<night>_<telescope>.pdf``
      * ``orientation_cache.ecsv``   plate solutions (re-runs are fast)

    Needs ost_photometry >= 0.10 and ASTAP (astap_cli) for plate solving.
"""

############################################################################
#                                  Input                                   #
############################################################################
#   Working directory of ``1_fetch.py``.
workspace: str = "archive_workspace/"

############################################################################
#                Additional options: only edit if necessary                #
############################################################################
#   Orientation change (deg, modulo 180) that starts a new mount session.
#   Within one night the orientation is stable to about 0.2 deg.
pa_tolerance: float = 0.5

#   Plate-solve one light frame per interval (minutes) plus block ends,
#   gaps and target changes; changes are bisected automatically.
solve_interval_minutes: float = 30.0

#   Seconds before an ASTAP run is abandoned.
solve_timeout: float = 120.0

#   Two frames belong to the same target if their field centres are closer
#   than this fraction of the field height. ``target_grouping`` = "position"
#   (default), "name" or "archive_object" (moving solar-system objects).
target_overlap_fraction: float = 0.5
target_grouping: str = "position"

#   Flat probability: time constant of the decay (days). Flats taken
#   ``tau_days`` away from a session start with p = exp(-1) before the dust
#   and vignetting checks.
tau_days: float = 2.0

#   Probability limits of the categories certain / likely / uncertain.
p_certain: float = 0.95
p_likely: float = 0.7
p_uncertain: float = 0.4

#   What to do without an applicable flat: "best_available" (use the best
#   candidate and warn), "skip_flat" (reduce without flat field),
#   "exclude_lights" (do not reduce those lights).
no_flat_policy: str = "best_available"

#   Reduce only lights with complete calibration: darks for their exposure
#   time and a flat of one of ``accepted_flat_categories``. Other lights are
#   marked 'incomplete' in the plan and skipped by 3_reduce_and_align.py;
#   overrides.force_units in calibration_plan.yaml releases a unit.
require_complete: bool = True
accepted_flat_categories: list[str] = ["certain", "likely"]
# accepted_flat_categories: list[str] = ["certain", "likely", "uncertain"]

#   Bias / darks: temperature tolerance (K), exposure tolerance
#   (max(dark_exptime_tolerance s, fraction x exposure time)), and the
#   search window (days).
temp_tolerance: float = 2.0
dark_exptime_tolerance: float = 0.5
dark_exptime_tolerance_fraction: float = 0.05
calibration_window_days: float = 30.0

#   Frames without a sensor temperature (no CCD-TEMP / SET-TEMP in the
#   header, e.g. SBIG STF-8300): "match_any" takes bias / darks of the same
#   camera setup at any temperature when none of the same temperature fit
#   (a warning in the plan names both temperatures); "exclude_lights" does
#   not reduce such lights.
unknown_temperature_policy: str = "match_any"
# unknown_temperature_policy: str = "exclude_lights"

#   Camera setups without bias frames: darks of at most this many seconds
#   (e.g. dark flats) are used as bias when longer darks exist, so these can
#   be scaled to the exposure times of the lights. None: off.
short_darks_as_bias_s: float | None = 1.0

#   Frames per series in missing_calibrations.ecsv (exposures still to take).
n_darks_to_take: int = 20
n_bias_to_take: int = 50

#   Worker processes for the image statistics (``None`` = half the CPUs).
n_cores_multiprocessing: int | None = None

############################################################################
#                               Libraries                                  #
############################################################################

import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

from astropy import log

log.setLevel("ERROR")

from ost_photometry import style, terminal_output
from ost_photometry.archive import read_manifest
from ost_photometry.reduce.grouping.plan import (
    PlanSettings,
    build_calibration_plan,
    missing_calibration_lines,
    read_overrides,
    report_lines,
    write_frames,
    write_missing_calibrations,
    write_plan,
)
from ost_photometry.reduce.grouping.plots import plot_night_timelines
from ost_photometry.reduce.grouping.requests import write_calibration_requests

############################################################################
#                                  Main                                    #
############################################################################


if __name__ == "__main__":
    start_time = time.time()
    terminal_output.print_header("Archive light curve 2/4: classify and group")
    work = Path(workspace).expanduser()
    manifest_path = work / "manifest.ecsv"
    if not manifest_path.is_file():
        raise SystemExit(f"{style.Bcolors.FAIL}No {manifest_path}; run 1_fetch.py first."
                         f"{style.Bcolors.ENDC}")
    plan_path = work / "calibration_plan.yaml"
    overrides = read_overrides(plan_path)
    settings = PlanSettings(
        temp_tolerance=temp_tolerance,
        pa_tolerance=pa_tolerance,
        solve_interval_minutes=solve_interval_minutes,
        solve_timeout=solve_timeout,
        target_overlap_fraction=target_overlap_fraction,
        target_grouping=target_grouping,
        dark_exptime_tolerance=dark_exptime_tolerance,
        dark_exptime_tolerance_fraction=dark_exptime_tolerance_fraction,
        calibration_window_days=calibration_window_days,
        no_flat_policy=no_flat_policy,
        unknown_temperature_policy=unknown_temperature_policy,
        short_darks_as_bias_s=short_darks_as_bias_s,
        require_complete=require_complete,
        accepted_flat_categories=list(accepted_flat_categories),
        n_cores_multiprocessing=n_cores_multiprocessing,
        flat={"tau_days": tau_days, "p_certain": p_certain, "p_likely": p_likely,
              "p_uncertain": p_uncertain},
    )
    plan = build_calibration_plan(
        read_manifest(manifest_path),
        work_dir=work,
        settings=settings,
        overrides=overrides,
        progress=terminal_output.progress_callback("plate solving"),
        log=lambda text: terminal_output.print_auto(text, indent=2),
    )
    write_plan(plan, plan_path)
    write_frames(plan, work / "calibration_groups.ecsv")
    plots = plot_night_timelines(plan, work)
    missing = write_missing_calibrations(plan, work / "missing_calibrations.ecsv",
                                         n_darks=n_darks_to_take, n_bias=n_bias_to_take)
    #   bias / darks for OST_OCS; labelled with the project folder (the
    #   workspace is usually <project>/archive_workspace)
    label = work.resolve().name
    if label == "archive_workspace":
        label = work.resolve().parent.name
    requests = write_calibration_requests(missing, work / "calibration_requests.json",
                                          workspace=label)["requests"]
    to_check = sum(bool(r["uncertain"]) for r in requests)
    missing_lines = missing_calibration_lines(missing)
    (work / "grouping_report.txt").write_text(
        "\n".join(report_lines(plan) + missing_lines) + "\n")
    terminal_output.print_section("Calibration plan")
    terminal_output.print_report(report_lines(plan, compact=True) + missing_lines, indent=2)
    terminal_output.print_done(start_time, {
        "Plan": f"{plan_path}  (edit 'overrides', then run this script again)",
        "Frames": work / "calibration_groups.ecsv",
        "Report": f"{work / 'grouping_report.txt'}  (all notes in full)",
        "Missing": f"{work / 'missing_calibrations.ecsv'}  ({len(missing)} series to take)",
        "OST_OCS": (f"{work / 'calibration_requests.json'}  (copy to the request folder on "
                    "the OMS" + (f"; {to_check} with uncertain settings to check first)"
                                 if to_check else ")")),
        "Timelines": f"{len(plots)} PDF(s) in {work / 'diagnostics' / 'calibration_groups'}",
    }, "3_reduce_and_align.py")
