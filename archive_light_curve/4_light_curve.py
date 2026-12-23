#! /usr/bin/python
# -*- coding: utf-8 -*-

"""
    Archive light curve, step 4 of 4: photometry of every registered frame
    and the light curve of the object over all nights.

      * links the registered frames of step 3 per filter into
        ``<output_dir>/light_curve/<target>/frames/<filter>/`` (one series per
        filter over all nights and cameras; narrow-band filters and filters
        with fewer than ``min_frames`` frames are left out, Clear / L only
        when there is no other filter: relative flux),
      * runs the photometry pipeline (extraction, correlation, calibration
        against a catalog per image, light-curve step) on these series.

    Output in ``<output_dir>/light_curve/<target>/``:
      * ``frames/series_summary.ecsv``      frames per filter, camera, night
      * ``tables/light_curves.ecsv``         one row per object, filter, epoch
                                             (mag, dmag of the differential
                                             product, airmass, FWHM, sky, ...)
      * ``tables/period_search.ecsv``        measured period per filter
      * ``tables/pier_flip_flat.ecsv``       flat correction per night with
                                             a meridian flip
      * ``results/lightcurves/``             light curves (JD, folded with the
                                             given or the measured period)
      * ``diagnostics/lightcurves/``         ensemble QC, residuals vs
                                             observables, periodograms

    Needs ost_photometry >= 0.10 and a WCS on the frames (ASTAP).
"""

############################################################################
#                                  Object                                  #
############################################################################
#   Name of the object. Without coordinates it is resolved with Simbad /
#   Sesame (proper motion included).
object_name: str = "?"
# object_name: str = "SZ Lyn"

#   Coordinates (optional): e.g. "07:27:39.95", "+24:20:11.52".
ra_object: str | None = None
dec_object: str | None = None

#   Ephemeris (optional): time of minimum / transit (ISO or JD), period in
#   days, and the transit / eclipse duration in hours. Without them the
#   light curve is drawn against time only.
transit_time: str | None = None
period: float | None = None
transit_duration: float | None = None

#   Period search on the differential light curve: "lombscargle" (pulsating
#   / rotating stars), "bls" (transits, eclipses), "both" or "none". Without
#   an ephemeris a significant period is used for the folded light curves.
#   Trial period range in days (``None``: automatic; narrow it when the
#   nights span more than ~3 months).
period_search: str = "both"
period_min: float | None = None
period_max: float | None = None

#   Flat-field correction from the stars across a meridian flip (per night
#   and filter): removes the steps the flat-field error causes when the
#   field lies rotated by 180° on the sensor after the flip.
pier_flip_flat_correction: bool = True

############################################################################
#                                  Input                                   #
############################################################################
#   Output directory of 3_reduce_and_align.py.
output_dir: str = "output/"

#   Target (name of the directory in <output_dir>/stacks/). ``None``: the
#   only target, or the one named like the object.
target: str | None = None

############################################################################
#                Additional options: only edit if necessary                #
############################################################################
#   Filters of the light curve. ``None`` = every broadband filter with at
#   least ``min_frames`` registered frames (Clear / L only when there is no
#   other filter; no catalog zero point, relative flux).
filters: list[str] | None = None
min_frames: int = 10

#   Cameras: only these (``None`` = all), or all but these. Camera ids as in
#   frame_quality.ecsv (e.g. "qhy600m", "st-8").
cameras: list[str] | None = None
exclude_cameras: list[str] = []

#   Use frames rejected by a quality selection in step 3 as well.
include_rejected: bool = False

#   Photometry: "APER" (aperture) or "PSF". Radii in units of the FWHM.
photometry_extraction_method: str = "APER"
radius_aperture: float = 1.0
inner_annulus_radius: float = 2.5
outer_annulus_radius: float = 4.0
radii_unit: str = "fwhm"

#   Source detection threshold (multiples of the background RMS) and the
#   FWHM search range (pixels). 5: more calibration stars per frame (HAT-P-20:
#   33 instead of 11 at 10).
multiplier_background_rms: float = 5.0
fwhm_estimate_min: float = 2.0
fwhm_estimate_max: float = 15.0

#   Calibration catalog ("auto": the first of Stetson, APASS, GaiaXP, SDSS
#   that covers the filters) and its magnitude range.
calibration_source: str = "auto"
magnitude_range: tuple[float, float] = (10.0, 16.0)
calibration_preset: str = "linear_fit_per_image"

#   Cross-match radius between the frames (arcsec) and the fraction of the
#   frames a star must be found in.
separation_limit: float = 2.0
min_detection_fraction: float = 0.3

#   Worker processes (``None`` = half the CPUs).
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

import astropy.units as u

from ost_photometry import style, terminal_output
from ost_photometry.analyze import analyze
from ost_photometry.analyze.pipeline import PipelineConfig
from ost_photometry.archive import safe_name
from ost_photometry.archive.light_curve import (
    list_targets,
    prepare_light_curve_series,
    series_lines,
    target_directory,
)

############################################################################
#                                  Main                                    #
############################################################################


def _choose_target(out: Path) -> str:
    if target:
        return target
    names = list_targets(out)
    if len(names) == 1:
        return names[0]
    wanted = safe_name(object_name)
    for name in names:
        if name.lower() == wanted.lower():
            return name
    raise SystemExit(
        f"{style.Bcolors.FAIL}Set 'target': registered targets in {out / 'stacks'}: "
        f"{', '.join(names) or 'none (run 3_reduce_and_align.py first)'}{style.Bcolors.ENDC}"
    )


if __name__ == "__main__":
    start_time = time.time()
    terminal_output.print_header("Archive light curve 4/4: photometry and light curve")
    if object_name in (None, "", "?"):
        raise SystemExit(f"{style.Bcolors.FAIL}Set object_name.{style.Bcolors.ENDC}")
    out = Path(output_dir).expanduser()
    name = _choose_target(out)
    lc_dir = out / "light_curve" / safe_name(name)

    terminal_output.print_section(f"Frames of target {name}")
    series, left_out = prepare_light_curve_series(
        target_directory(out, name),
        lc_dir / "frames",
        filters=filters,
        min_frames=min_frames,
        cameras=cameras,
        exclude_cameras=exclude_cameras,
        include_rejected=include_rejected,
    )
    terminal_output.print_report(series_lines(series, left_out), indent=2)
    if not series:
        raise SystemExit(f"{style.Bcolors.FAIL}No filter with at least {min_frames} usable "
                         f"frames.{style.Bcolors.ENDC}")

    filter_list = [s.filter for s in series]
    image_paths = {s.filter: str(s.directory) + "/" for s in series}

    with_ephemeris = transit_time is not None and period is not None
    coordinates = {}
    if ra_object and dec_object:
        coordinates = {"ra_objects": [ra_object], "dec_objects": [dec_object],
                       "ra_unit": u.hourangle, "dec_unit": u.deg}
    observation = analyze.Observation(
        object_names=[object_name],
        transit_times=[transit_time] if with_ephemeris else None,
        periods=[period] if with_ephemeris else None,
        transit_durations=[transit_duration],
        **coordinates,
    )

    color = None
    if len(filter_list) >= 2:
        color = (filter_list[0], filter_list[1])
    config = PipelineConfig.from_preset(
        calibration_preset,
        overrides=dict(
            fwhm_estimate_min=fwhm_estimate_min,
            fwhm_estimate_max=fwhm_estimate_max,
            n_cores_multiprocessing=n_cores_multiprocessing,
            multiplier_background_rms=multiplier_background_rms,
            multiplier_background_rms_epsf=multiplier_background_rms,
            photometry_extraction_method=photometry_extraction_method,
            radius_aperture=radius_aperture,
            inner_annulus_radius=inner_annulus_radius,
            outer_annulus_radius=outer_annulus_radius,
            radii_unit=radii_unit,
            reference_image_index="auto",
            min_detection_fraction=min_detection_fraction,
            separation_limit=separation_limit * u.arcsec,
            calibration_source=calibration_source,
            calibration_catalog_mag_range=magnitude_range,
            color_indices={color[1]: color} if color else None,
            light_curve_color=f"{color[0]}-{color[1]}" if color else None,
            skip_light_curve=False,
            light_curve_period_search=period_search,
            light_curve_period_min=period_min,
            light_curve_period_max=period_max,
            pier_flip_flat_correction=pier_flip_flat_correction,
            plot_light_curve_calibration_objects=True,
            skip_derive_limiting_magnitude=True,
        ),
    )

    terminal_output.print_section("Photometry")
    observation.run_pipeline(
        filter_list,
        image_paths=image_paths,
        output_dir=str(lc_dir) + "/",
        config=config,
        extraction_mode="multi",
    )
    terminal_output.print_done(start_time, {
        "Light curves": lc_dir / "tables" / "light_curves.ecsv",
        "Plots": lc_dir / "results" / "lightcurves",
        "Diagnostics": lc_dir / "diagnostics" / "lightcurves",
        "Frames": lc_dir / "frames" / "series_summary.ecsv",
    })
