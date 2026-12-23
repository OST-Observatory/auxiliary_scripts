# Archive light curve: all frames of an object to one light curve

Scripts that take an object from the
[OST data archive](https://polaris.astro.physik.uni-potsdam.de/data_archive/),
fetch every frame of it from all observation runs, calibrate each night with
the right bias / dark / flat frames, register all frames onto one grid and
measure the light curve of the object over all nights.

Steps 1–3 are the [archive pipeline](../archive_pipeline/README.md) set up
for light curves (object mode, every usable frame registered, no quality
selection); step 4 is the photometry of
`reduction_scripts_students` (C7) on the registered frames.

Needs `ost_photometry` ≥ 0.10 and ASTAP (`astap_cli`) for plate solving.

| Script | Role |
|--------|------|
| `1_fetch.py` | Download all science frames of `object_name` (every run), the bias / dark / flat candidates of these runs and of neighbouring runs, and darks / bias from the archive's finder for exposures without them. Content-addressed cache: a later run only adds new frames. |
| `2_classify_and_group.py` | Frame types, electronic setups, targets by sky position, camera orientation, mount sessions, flat probabilities, reduction units (same as the archive pipeline). Writes `calibration_plan.yaml`, `grouping_report.txt`, `missing_calibrations.ecsv`. |
| `3_reduce_and_align.py` | Masters, lights reduced per unit, then per target every frame of all nights, cameras and filters registered onto one grid (`shift_method = "wcs"`). Only frames without stars are left out; an optional FWHM / roundness selection keeps the rejected frames registered. A stack per camera and filter as a deep image of the field. |
| `4_light_curve.py` | Links the registered frames per filter (one series per filter over all nights and cameras; narrow band and filters with fewer than `min_frames` frames left out; Clear / L only when there is no other filter, as relative flux) and runs the photometry: extraction, cross-match, calibration against a catalog per image, light curves, differential product, residual diagnostics, period search (`period_search`: Lomb–Scargle and BLS; without an ephemeris the measured period folds the curves). Nights with a meridian flip get a flat correction from the stars across the flip (`pier_flip_flat_correction`). |

```bash
export OST_ARCHIVE_USER=...        # or answer the prompt
keyring set ost_archive $OST_ARCHIVE_USER   # once: password into KWallet / GNOME Keyring
python 1_fetch.py                  # object_name = "SZ Lyn"
python 2_classify_and_group.py
# check grouping_report.txt; correct 'overrides' in calibration_plan.yaml
# if needed and run step 2 again
python 3_reduce_and_align.py
# check stacks/<target>/diagnostics/frame_quality/*.pdf and the stacks
python 4_light_curve.py            # object_name, optional period / transit_time
```

## Concept

- **Calibration per night, registration over all nights.** Each night (mount
  session × electronic setup) gets its own masters; every frame of the
  target is then put on one pixel grid, also frames of other cameras
  (`shift_method = "wcs"`: reprojection with the plate solutions). Lights
  without complete calibration are left out unless `reduce_incomplete =
  True` (see `grouping_report.txt`).
- **One series per filter over all cameras.** The calibration against the
  catalog per image (with colour term) and the differential product
  (object / quiet comparison ensemble) take out differences between
  cameras and nights. `cameras` / `exclude_cameras` restrict the series
  when a camera does not fit (e.g. a different filter set).
- **Every usable frame.** Frames without stars (clouds, failed exposures)
  and frames that could not be registered are left out; bad epochs (thin
  clouds) are flagged later in `light_curves.ecsv` (`flag_epoch`), not
  removed. Frames rejected by an optional selection in step 3
  (`fwhm_max_px`, ...) stay registered; step 4 leaves them out by default
  and uses them with `include_rejected = True`.
- **Target.** Step 2 groups frames by field position; step 4 uses the only
  target or the one named like the object (`target` to choose another).

## Output

| Path | Content |
|------|---------|
| `output/stacks/<target>/aligned_lights/` | registered frames of all nights, cameras and filters |
| `output/stacks/<target>/frame_quality.ecsv` | FWHM, stars, sky, camera per frame |
| `output/stacks/<target>/<camera>/combined_filter_<F>.fit` | deep stacks |
| `output/light_curve/<target>/frames/<F>/` | links of the frames of the light curve |
| `output/light_curve/<target>/frames/series_summary.ecsv` | frames per filter, camera, night |
| `output/light_curve/<target>/tables/light_curves.ecsv` | one row per star, filter and epoch: `mag`, `dmag` (differential), airmass, FWHM, sky, sensor position, flags |
| `output/light_curve/<target>/results/lightcurves/` | light curves (time; phase with an ephemeris) |
| `output/light_curve/<target>/diagnostics/lightcurves/` | ensemble QC, residuals vs observables with the joint fit |

## Limits

- Frames of very different pointings end up mostly outside the grid of the
  reference frame; step 2 then makes separate targets (field clusters),
  and each gets its own light curve.
- Without ASTAP neither the camera orientation (step 2) nor the WCS
  registration (step 3) work; `shift_method = "aa_true"` in step 3 needs
  no plate solving but fails between cameras of different orientation.
- Disk: the registered frames are kept (about the size of the raw frames);
  `keep_reduced_lights = False` (default) keeps them only once.
