#! /usr/bin/python
# -*- coding: utf-8 -*-

"""
    Archive light curve, step 3 of 4: reduce all lights and register them
    onto one grid.

      * one bias / dark / flat master per calibration group, lights reduced
        per unit (mount session x electronic setup) with exactly the
        masters the plan assigns (as ``archive_pipeline/3_reduce_and_stack.py``),
      * per target: frame quality, registration of every frame of all
        nights, cameras and filters onto one grid (sharpest frame of the
        finest pixel scale). No quality selection by default: a light
        curve needs every usable epoch; only frames without stars are left
        out.
      * a stack per camera and filter as a deep image of the field (to find
        the object and check the comparison stars).

    Output in ``output_dir``:
      * ``masters/<master_id>/``, ``reduced/<unit_id>/``
      * ``stacks/<target>/aligned_lights/``   registered frames (input of step 4)
      * ``stacks/<target>/frame_quality.ecsv`` FWHM, stars, sky per frame
      * ``stacks/<target>/<camera>/combined_filter_<F>.fit``
      * ``stacks/summary.ecsv``

    Needs ost_photometry >= 0.10 (and ASTAP for shift_method = "wcs" when
    the frames carry no WCS yet).
"""

############################################################################
#                                  Input                                   #
############################################################################
#   Working directory of 1_fetch.py / 2_classify_and_group.py, and the
#   output directory.
workspace: str = "archive_workspace/"
output_dir: str = "output/"

#   Targets to process (names as in calibration_plan.yaml). ``None`` = all.
targets: list[str] | None = None

############################################################################
#                Additional options: only edit if necessary                #
############################################################################
#   Cosmic rays: every frame is measured on its own, so remove them per
#   frame (True). "auto" only removes them in small stacks.
rm_cosmic_rays: bool | str = True

#   Read noise / gain: "auto" uses measured values from bias / flat pairs
#   when the readout mode is not in the header, else the camera catalog.
camera_noise_source: str = "auto"
binning_mode: str = "auto"
gain: float | None = None
read_noise: float | None = None

#   Reuse masters of an earlier run.
reuse_masters: bool = True

#   Reduce lights also when the plan marks their calibration incomplete.
reduce_incomplete: bool = False

#   Optional quality selection (None = keep every frame with stars). Frames
#   rejected here are still registered (align_rejected) and can be used in
#   step 4 with include_rejected = True.
fwhm_max_px: float | None = None
fwhm_max_arcsec: float | None = None
roundness_max: float | None = None
n_stars_min: int | None = None

#   Registration: "wcs" (plate solutions, robust over nights and cameras)
#   or "aa_true" (star patterns, no plate solving needed).
shift_method: str = "wcs"

#   Deep stack per camera and filter.
stack_method: str = "average"
stack_weighting: str = "fwhm"

#   Keep the reduced frames next to the registered copies (doubles disk use).
keep_reduced_lights: bool = False

#   Worker processes (``None`` = half the CPUs).
n_cores_multiprocessing: int | None = None

#   Float type of written frames.
storage_dtype: str = "float32"

############################################################################
#                               Libraries                                  #
############################################################################

import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

from astropy import log

log.setLevel("ERROR")

from astropy.table import Table

from ost_photometry import terminal_output
from ost_photometry.reduce.grouping.plan import load_plan
from ost_photometry.reduce.workflow.combine import StackSettings, stack_planned
from ost_photometry.reduce.workflow.groups import ReductionSettings, reduce_planned

############################################################################
#                                  Main                                    #
############################################################################


def build_frame_selection() -> dict | None:
    """Optional rejection criteria; ``None`` keeps every frame with stars."""
    if fwhm_max_px is not None and fwhm_max_arcsec is not None:
        raise ValueError("Set either fwhm_max_px or fwhm_max_arcsec, not both.")
    selection: dict = {"min_frames": 1}
    if fwhm_max_px is not None:
        selection.update(fwhm_max=float(fwhm_max_px), fwhm_unit="px")
    elif fwhm_max_arcsec is not None:
        selection.update(fwhm_max=float(fwhm_max_arcsec), fwhm_unit="arcsec")
    if roundness_max is not None:
        selection["roundness_max"] = float(roundness_max)
    if n_stars_min is not None:
        selection["n_stars_min"] = int(n_stars_min)
    return selection


if __name__ == "__main__":
    start_time = time.time()
    work = Path(workspace).expanduser()
    out = Path(output_dir).expanduser()
    plan = load_plan(work / "calibration_plan.yaml")
    frames = Table.read(work / "calibration_groups.ecsv", format="ascii.ecsv")
    terminal_output.print_header("Archive light curve 3/4: reduce and register")

    terminal_output.print_section("Masters and reduction")
    reports, reduction = reduce_planned(
        plan,
        frames,
        out,
        ReductionSettings(
            rm_cosmic_rays=rm_cosmic_rays,
            camera_noise_source=camera_noise_source,
            binning_mode=binning_mode,
            gain=gain,
            read_noise=read_noise,
            n_cores_multiprocessing=n_cores_multiprocessing,
            reuse_masters=reuse_masters,
            storage_dtype=storage_dtype,
            reduce_incomplete=reduce_incomplete,
        ),
        log=lambda text: terminal_output.print_auto(text, indent=2),
    )
    notes = [(unit_id, note) for unit_id, report in reports.items()
             for note in dict.fromkeys(report.notes)]
    if notes:
        terminal_output.print_section("Notes of the reduction units")
        for unit_id, note in notes:
            terminal_output.print_auto(f"{unit_id}: {note}", indent=2)

    terminal_output.print_section("Registration")
    summary = stack_planned(
        plan,
        frames,
        reduction,
        out,
        StackSettings(
            frame_selection=build_frame_selection(),
            stack_weighting=stack_weighting,
            stack_method=stack_method,
            shift_method=shift_method,
            keep_aligned_lights=True,
            keep_reduced_lights=keep_reduced_lights,
            align_rejected=True,
            n_cores_multiprocessing=n_cores_multiprocessing,
        ),
        targets=targets,
        log=lambda text: terminal_output.print_auto(text, indent=2),
    )

    terminal_output.print_section("Registered targets")
    for row in summary:
        terminal_output.print_to_terminal(
            f"{row['target_name']:20s} {row['camera']:12s} {row['filter']:8s} "
            f"{row['n_images']:4d} frames {row['exposure_s'] / 60:7.1f} min",
            indent=2, style_name="NORMAL")
    terminal_output.print_done(
        start_time, {"Registered frames": out / "stacks" / "<target>" / "aligned_lights"},
        "4_light_curve.py")
