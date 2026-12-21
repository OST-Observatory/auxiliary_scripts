#! /usr/bin/python
# -*- coding: utf-8 -*-

"""
    Archive pipeline, step 1 of 3: fetch the frames of an object or an
    observation run from the OST data archive.

    Downloaded:
      * the science frames of the request (all targets of a run, or all
        frames of an object over all its runs),
      * every bias / dark / flat candidate of these runs and of the
        neighbouring runs within ``calib_window_days``.
    Recorded as metadata only (not downloaded): other light frames in that
    window; they show when another camera was mounted at the telescope.

    Files land in a content-addressed cache (``cache_dir``) and are never
    downloaded twice. The result is ``<workspace>/manifest.ecsv``, the input
    of ``2_classify_and_group.py``.

    Credentials: OST_ARCHIVE_USER in the environment and the password in
    the system keyring (KWallet / GNOME Keyring; once:
    ``keyring set ost_archive <user name>``), or OST_ARCHIVE_PASSWORD, or
    answer the prompt. Anonymous access works for public
    runs but is limited to 60 requests per minute.

    Instead of the archive, a local directory tree can be used
    (``local_directory``); the archive is then not contacted.

    Needs ost_photometry >= 0.6.
"""

############################################################################
#                                 Request                                  #
############################################################################
#   Either an object (all its runs) ...
object_name: str | None = None
# object_name: str | None = "M57"

#   ... or an observation run (all targets of that night).
run_name: str | None = "?"
# run_name: str | None = "2022-03-08"

#   Run mode only: restrict the science frames to these targets
#   (archive names, case and spaces ignored). ``None`` = all targets.
targets: list[str] | None = None
# targets: list[str] | None = ["M57", "M104"]

#   Alternative: a local directory tree with FITS files (no archive access).
local_directory: str | None = None

############################################################################
#                Additional options: only edit if necessary                #
############################################################################
#   Days around the run(s) searched for calibration frames.
calib_window_days: float = 7.0

#   Anonymous access (public runs only, slow rate limit).
anonymous: bool = False

#   Science exposures without matching darks (same camera, binning, gain,
#   offset, readout mode, exposure time, temperature +-2 K) or setups
#   without bias in the window: ask the archive's dark / bias finder and
#   download the frames of the closest run. Needs a login (not anonymous).
use_dark_finder: bool = True
finder_kinds: list[str] = ["dark", "bias"]

#   Darks match lights within max(dark_exptime_tolerance s,
#   fraction x exposure time) -- as in 2_classify_and_group.py.
dark_exptime_tolerance: float = 0.5
dark_exptime_tolerance_fraction: float = 0.05

#   Download also the context frames (other lights in the window). Only
#   their metadata is needed for the grouping.
download_context: bool = False

#   Seconds to wait for one archive answer. Slow file listings are also
#   requested again with smaller pages automatically.
archive_timeout: float = 120.0

#   Archive URL.
archive_url: str = "https://polaris.astro.physik.uni-potsdam.de/data_archive"

#   File cache shared by all requests, and the working directory of this
#   request.
cache_dir: str = "~/.cache/ost_archive"
workspace: str = "archive_workspace/"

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
from ost_photometry.archive import (
    ArchiveClient,
    fetch_dataset,
    manifest_from_directory,
    write_manifest,
)
from ost_photometry.reduce.grouping.plan import read_overrides

############################################################################
#                                  Main                                    #
############################################################################


def _log(text: str) -> None:
    terminal_output.print_auto(text, indent=2)


if __name__ == "__main__":
    start_time = time.time()
    terminal_output.print_header("Archive pipeline 1/5: fetch frames")
    work = Path(workspace).expanduser()
    work.mkdir(parents=True, exist_ok=True)

    if local_directory:
        manifest = manifest_from_directory(Path(local_directory).expanduser())
        report_lines = [f"Local directory {local_directory}: {len(manifest)} FITS frames"]
    else:
        if (run_name in (None, "?")) == (object_name in (None, "?")):
            raise SystemExit(
                f"{style.Bcolors.FAIL}Set exactly one of object_name or run_name "
                f"(or local_directory).{style.Bcolors.ENDC}"
            )
        terminal_output.print_section("Archive query")
        client = ArchiveClient(archive_url, timeout=archive_timeout, log=_log)
        if not anonymous:
            client.login()
            _log(f"Logged in as {client.username}")
        #   readout modes set by hand in the plan of an earlier step 2
        #   (overrides.readout_modes, for MaxIm "Fast" / "Normal" frames)
        mode_rules = read_overrides(work / "calibration_plan.yaml").readout_mode_rules()
        if mode_rules:
            _log("Readout modes from calibration_plan.yaml: "
                 + "; ".join(rule.describe() for rule in mode_rules))
        manifest, report = fetch_dataset(
            client,
            object_name=object_name if object_name not in (None, "?") else None,
            run_name=run_name if run_name not in (None, "?") else None,
            targets=targets,
            calib_window_days=calib_window_days,
            cache_dir=Path(cache_dir).expanduser(),
            download_context=download_context,
            use_dark_finder=use_dark_finder,
            finder_kinds=finder_kinds,
            exptime_tolerance=dark_exptime_tolerance,
            exptime_tolerance_fraction=dark_exptime_tolerance_fraction,
            readout_mode_rules=mode_rules,
            progress=terminal_output.progress_callback("files"),
            log=_log,
        )
        report_lines = report.lines()
        client.logout()

    path = write_manifest(manifest, work / "manifest.ecsv")
    (work / "fetch_report.txt").write_text("\n".join(report_lines) + "\n")
    terminal_output.print_section("Summary")
    terminal_output.print_report(report_lines, indent=2)
    terminal_output.print_done(start_time, {"Manifest": path}, "2_classify_and_group.py")
