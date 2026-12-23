# Archive pipeline: fetch, group, reduce, stack

Scripts that take an object or an observation run from the
[OST data archive](https://polaris.astro.physik.uni-potsdam.de/data_archive/),
work out which calibration frames belong to which science frames, reduce
everything with the right masters, stack every target and, optionally,
re-stack and compose colour images.

Needs `ost_photometry` ≥ 0.6 and ASTAP (`astap_cli`) for plate solving.

| Script | Role |
|--------|------|
| `1_fetch.py` | Download the science frames of an object or run, all bias / dark / flat candidates of these runs and of neighbouring runs (`calib_window_days`), and metadata of other lights in that window. Science exposures without matching darks, and setups without bias, get frames from the archive's dark / bias finder (`use_dark_finder`, `finder_kinds`, needs a login). Content-addressed cache, checksums verified. Works also on a local directory tree (`local_directory`). |
| `2_classify_and_group.py` | Frame types from the archive (manual, else effective type; image statistics only for archive `UK` / local data, a disagreement is reported in column `type_conflict`), electronic setups, targets by sky position, camera orientation (archive WCS or local ASTAP), mount sessions, flat probabilities, reduction units. Writes `calibration_plan.yaml`, `calibration_groups.ecsv`, `missing_calibrations.ecsv`, `calibration_requests.json` (for OST_OCS) and timeline plots. Lights without complete calibration are marked incomplete. |
| `3_reduce_and_stack.py` | Masters per calibration group, lights per unit, then per target: quality selection (same parameter block as `astro_imaging/1_reduce_and_stack.py`, per target × camera × filter), registration onto one grid, weighted stack per camera and filter over all nights; optional camera combination. |
| `4_restack.py` (optional) | Re-stack the registered frames (`keep_aligned_lights = True` in step 3) with another selection / weighting, without reducing and registering again. Frames rejected in step 3 can be brought back only if step 3 ran with `align_rejected = True`. |
| `5_color_composite.py` (optional) | Colour image per target from the stacks of step 3 or 4 (`source`): palettes `rgb`, `lrgb`, `sho`, `hoo`, `custom` or `auto`, camera combination or one image per camera; same processing options as `astro_imaging/3_color_composite.py`. Writes `color/<target>/<target>_<palette>.tif / .png / .jpg`. |

```bash
export OST_ARCHIVE_USER=...        # or answer the prompt
keyring set ost_archive $OST_ARCHIVE_USER   # once: password into KWallet / GNOME Keyring
python 1_fetch.py                  # run_name = "2022-03-08" or object_name = "M57"
python 2_classify_and_group.py
# check grouping_report.txt and diagnostics/calibration_groups/*.pdf,
# correct the 'overrides' block in calibration_plan.yaml if needed, re-run step 2
python 3_reduce_and_stack.py
# optional: look at stacks/<target>/diagnostics/frame_quality/*.pdf, adjust the
# selection in 4_restack.py and compare the stacks in output/restack/
python 4_restack.py
# optional: colour images per target (from stacks/ or restack/)
python 5_color_composite.py
```

Light curves of an object over all its nights: [`../archive_light_curve/`](../archive_light_curve/README.md)
(same steps 1–3 set up for photometry of every frame, then the light curve).

## Concept

Calibration and stacking use different groupings.

| Level | Key | Used for |
|-------|-----|----------|
| Electronic setup | camera, binning, readout mode, gain, offset, temperature (±2 K) | bias and darks; reusable across nights |
| Mount session | camera, telescope, orientation mod 180°, parity, pixel scale | time block without remounting |
| Flat group | camera, binning, filter, mount session | flats |
| Target | cluster of field centres (not the `OBJECT` name) | reference frame, selection, stack |

Calibration runs per **reduction unit** (mount session × night × electronic
setup): all targets of a night share the same masters. When the camera stays
mounted for weeks, one session spans many nights; every night still gets its
own darks and the flat set nearest in time among the best (certain / likely)
candidates. Stacking runs per **target ×
camera × filter** over all sessions and nights in which the target appears.
All filters and cameras of a target are registered onto one grid.

**Why orientation and not flats?** Plate solutions of the test data show the
camera orientation stable to 0.2° within a night (also across meridian
flips) but changing by 8°–66° between nights. Flats reveal a rotation only
above roughly 90°: their sharp dust donuts sit on the sensor window and
rotate with the camera. The dust pattern is still useful as a fingerprint of
"same camera, same dust state".

## Flat probabilities

| Category | Meaning |
|----------|---------|
| certain | flats taken during the session, or p ≥ 0.95 |
| likely | p ≥ 0.7, e.g. dawn flats after the session with matching dust pattern |
| uncertain | p ≥ 0.4, used with a warning |
| rejected | other session or camera in between, different binning, or too far away |

p starts from `exp(-Δt/τ)` (τ = 2 days) and is multiplied by likelihood
factors: dust pattern matches (×3) or differs (×0.2), vignetting differs
(×0.1). Flats before and after a session are combined when both are at
least "likely". Without an applicable flat, `no_flat_policy` decides
(`best_available`, `skip_flat`, `exclude_lights`).

Frames without a sensor temperature (no `CCD-TEMP` / `SET-TEMP`, e.g. SBIG
STF-8300): with `unknown_temperature_policy = "match_any"` (default) bias and
darks of the same camera setup at any temperature are used when none of the
same temperature fit, with a warning in the unit notes that names both
temperatures; `1_fetch.py` searches the archive accordingly (also with a
warning). `"exclude_lights"` leaves such lights out of the reduction.

Camera setups without bias frames: darks of at most `short_darks_as_bias_s`
(default 1 s, e.g. dark flats) become the bias when longer darks of the setup
exist, so those can be scaled to the light exposure times (a note in the
plan; `None` switches it off). With only short darks they stay darks.

## Only complete calibration is reduced

With `require_complete = True` (default) a unit's lights are reduced only if
darks match their exposure time (`max(0.5 s, 5 %)`, or scaled with a bias)
and their filter has a flat of an accepted category
(`accepted_flat_categories`, default certain + likely). Other lights are
skipped by `3_reduce_and_stack.py` (`reduce_incomplete = True` or
`overrides.force_units` reduces them anyway) and marked `status:
incomplete` in the plan.

The report (terminal and `grouping_report.txt`) starts with how many lights
are reduced and lists the units as *ready*, *partly complete* (some
filters / exposure times blocked) and *waiting for calibration frames*,
each with what is missing and for how many lights; per target the number
of reduced lights. In the terminal, long flat notes are shortened;
`grouping_report.txt` has them in full.
`missing_calibrations.ecsv` lists the bias / dark series still to take
(camera, binning, gain, offset, readout mode, temperature, exposure time,
number of frames); the report groups them per camera setup. Settings
missing in the FITS headers are shown as `?` (`nan` in the ECSV).
Column `uncertain` names settings the headers do not give reliably:
missing values, MaxIm DL's `Fast` / `Normal` / `Slow` instead of the QHY
readout mode (`GAIN` / `OFFSET` are the driver settings and stay trusted),
no `READOUTM` for a camera with selectable modes, an unknown camera.

Filter names are unified (`H alpha`, `H_alpha`, `Ha` -> `Halpha`; `O III`
-> `OIII`; `S II` -> `SII`; also `Hbeta`, `NII`, `Clear`), so the spellings
share flats and stacks. Frames without `GAIN` / `OFFSET` in the header
join the setup of the other frames of their camera when that is
unambiguous (report line and column `assumed_settings`). After updating
ost_photometry run step 2 again: step 3 refuses a plan with the old
spellings.

### Taking them with OST_OCS

`calibration_requests.json` holds the same series as requests for the
observatory control system (format: `ost_observatory_control_system`,
`docs/schnittstellen/kalibrierauftraege_v1.md`). Copy it to the request
folder on the OMS (`incoming/`); OST_OCS takes the series unattended when
the camera is free, neither N.I.N.A. nor MaxIm DL is running, it is dark and
the set temperature can be reached. Requests with a non-empty `uncertain`
list are not taken: fill in the right values (observing log, usual camera
settings), empty `uncertain` and put the file into `incoming/` again. For
a readout mode it is better to set it in `overrides.readout_modes` (below)
and run step 2 again: then the request names the mode, and steps 1 and 2
use the new darks for these lights. The request folder is
`C:\Users\OMS Admin\OST_cloud\OST\calibration_requests\` (synchronised
for all telescope users).
Progress is in `<name>.status.json` next to the file and on the dashboard.
New frames reach the archive as usual; the next run of `1_fetch.py` finds
them with the dark finder.

## Overrides (`calibration_plan.yaml`)

```yaml
overrides:
  exclude_frames: ["123456"]                      # archive pk / frame id
  frame_types: {"123457": flat}
  session_breaks: ["123500"]                      # remount the orientation did not show
  merge_sessions: [[S20220308_01_qhy600m, S20220309_01_qhy600m]]
  force_flats: {S20220308_01_qhy600m: {V: [FS_20220308_qhy600m_3x3_V]}}
  merge_targets: [["M31 panel 1", "M31 panel 2"]]
  rename_targets: {T03: "NGC 7000"}
  no_stack_targets: ["field_283.396+33.029"]
  force_units: [U02_S20260326_02_qhy600m]         # reduce despite incomplete calibration
  readout_modes:                                  # MaxIm "Fast" / "Normal" -> driver mode
    - {camera: qhy600m, mode: Extend Fullwell Mode-2CMS, until: 2022-06-30}
```

### Readout modes the headers do not name

MaxIm DL writes its own `Fast` / `Normal` / `Slow` into `READOUTM` of QHY
frames instead of the driver mode (`GAIN` / `OFFSET` are the driver
settings). Such frames get a mode in this order:

1. `overrides.readout_modes`: the first rule whose camera matches and whose
   nights (`from` / `until`, date of the evening, both optional) contain the
   frame. Only frames without a named mode are changed. Step 1 reads the
   rules from the plan of an earlier step 2, so the dark finder fetches
   darks of that mode.
2. The bias level: a setup without a named mode joins the one setup of the
   same camera, binning, gain and offset with a named mode whose raw level
   agrees within 5 times the noise. Compared are the bias frames, else the
   shortest darks (dark current neglected), so it needs some bias / darks
   of its own (e.g. darks for the flats). Several or no agreeing modes:
   the setup keeps `unknown` and the report says so.

Without a rule the dark finder accepts frames of any mode for these lights;
step 2 keeps those whose level matches. Column `assumed_settings` of
`calibration_groups.ecsv` names the assumption per frame
(`readout mode ... (overrides.readout_modes)` or `(bias level)`).

Edit, then run `2_classify_and_group.py` again (plate solutions are cached).

## Output

| Path | Content |
|------|---------|
| `<workspace>/manifest.ecsv` | all frames with archive and header metadata |
| `<workspace>/calibration_groups.ecsv` | frame type, setup, session, target, flat set, masters per frame |
| `<workspace>/calibration_plan.yaml` | units (with status and blocked filters / exposure times), masters, targets, flat candidates with probabilities |
| `<workspace>/missing_calibrations.ecsv` | bias / dark series to take for complete calibration |
| `<workspace>/calibration_requests.json` | the same series as requests for OST_OCS |
| `<workspace>/diagnostics/calibration_groups/timeline_*.pdf` | orientation and frames over the night |
| `<output>/masters/`, `<output>/reduced/<unit>/` | masters and reduced lights (e-/s) |
| `<output>/stacks/<target>/<camera>/combined_filter_<F>.fit` | stacks |
| `<output>/stacks/<target>/on_object/<camera>/combined_filter_<F>.fit` | stacks on a moving object (planet, Moon, minor planet, comet; header `MOVOBJ`, `MOVREFJD`) |
| `<output>/stacks/summary.ecsv` | targets, cameras, filters, frames, exposure |
| `<output>/color/<target>/` | colour images of step 5 (16-bit TIFF, PNG, JPEG) |

## Limits

- Spectroscopy frames are excluded (archive classification or spectral
  structure); this pipeline is for imaging.
- Moving solar-system objects: set `target_grouping = "archive_object"` (one
  target despite the motion). Steps 3 and 4 write a second stack on the
  object (`moving_objects`; planets and the Moon by the target name): every
  frame aligned on the stars is shifted by the object's motion between its
  mid-exposure and the mean mid-exposure of all frames, the same for every
  filter, so colour images have no colour fringe. Positions from JPL
  Horizons (network); planets and the Moon fall back to astropy offline.
  Without an ephemeris only a warning; the star stack is always written. The
  shift is a second (bicubic) interpolation after the alignment on the
  stars. With `moving_object_composite = True` (default) `composite/` holds
  the object and its moons from the object stack and the stars from the
  star stack; use it as `stacks_dir` of `5_color_composite.py`.
- Nights without solvable lights give unverified sessions; flat assignment
  then relies on time, dust and camera changes only.
- Mount sessions are not written back to the archive.

## Terminal output

Every script starts with a title, then one blue line per step with the
details indented below it; problems (missing darks, incomplete units,
retries) are yellow, results green. Progress bars start below the line they
belong to. Messages for every single frame (plate solving, WCS shift of each
aligned frame) are hidden; set `OST_PHOTOMETRY_VERBOSE=1` to see them:

```
OST_PHOTOMETRY_VERBOSE=1 python 3_reduce_and_stack.py
```
