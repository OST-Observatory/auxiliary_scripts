#! /usr/bin/python
# -*- coding: utf-8 -*-

"""
    Astro imaging, step 3: colour image from the per-filter stacks.

    Reads the stacks ``combined_filter_<F>.fit`` written by
    ``1_reduce_and_stack.py`` (or ``2_restack.py``) - all filters on one
    pixel grid - mixes them into R, G and B, neutralises the sky, optionally
    removes gradients and balances the colours on the stars, stretches and
    writes a 16-bit TIFF (for further processing in Siril, PixInsight,
    GIMP) plus PNG / JPEG previews.

    Palettes: ``rgb`` (R, G or V, B), ``lrgb`` (plus Clear / L as
    luminance), ``sho`` (SII, Halpha, OIII), ``hoo`` (Halpha, OIII, OIII),
    ``custom`` (free mix, e.g. Halpha into red), ``auto`` (from the filters).

    Output in ``output_dir``: ``<name>_<palette>.tif / .png / .jpg``; the
    TIFF description holds the processing log (JSON).

    Needs ost_photometry >= 0.6.
"""

############################################################################
#                                  Input                                   #
############################################################################
#   Directory with the stacks: ``output/`` of 1_reduce_and_stack.py or
#   ``output/restack/`` of 2_restack.py.
stacks_dir: str = "output/"

#   Where the images go (``None`` = ``<stacks_dir>/color/``).
output_dir: str | None = None

#   File name stem (``None`` = OBJECT keyword of the stacks).
name: str | None = None

############################################################################
#                                 Palette                                  #
############################################################################
#   "auto", "rgb", "lrgb", "sho", "hoo" or "custom".
palette: str = "auto"

#   For palette = "custom": filters and weights per channel. Filter names as
#   in the headers or short (Ha, OIII, SII, L for Clear), e.g. Halpha into
#   the red channel of an RGB image:
custom_mix: dict | None = None
# custom_mix: dict | None = {
#     "R": {"Ha": 0.7, "R": 0.3},
#     "G": {"V": 1.0},
#     "B": {"B": 1.0},
# }
#   Luminance (any palette; LRGB uses Clear by default): a filter, e.g.
#   "Clear", or a weighted mix of filters. "RGB" stands for the colour
#   channels themselves (synthetic luminance). Every component is scaled to
#   the same sky noise before mixing, so the weights are shares of the
#   signal-to-noise (Halpha with 0.3 adds visible nebula detail although it
#   is much fainter than Clear). ``None`` = the palette's own.
luminance: str | dict | None = None
# luminance: str | dict | None = {"Clear": 0.7, "Ha": 0.3}
# luminance: str | dict | None = {"Clear": 0.5, "RGB": 0.5}
#   How strongly the luminance replaces the brightness of the colour image:
#   1 = fully (classic LRGB), 0.5 = half luminance, half colour channels.
luminance_weight: float = 1.0

############################################################################
#                               Processing                                 #
############################################################################
#   Set the sky of every channel to the same (grey) level.
neutralize_background: bool = True

#   Cut the image to the field all filters cover (no coloured edges).
crop_to_common_field: bool = True

#   Replace cold / dead pixels (black dots after stretching).
cosmetic_correction: bool = True

#   Remove banding (faint stripes of the camera read-out, as Siril "Canon
#   Banding Reduction", but automatic): "horizontal" or "vertical" (stripes
#   as they appear in the image), "both", or ``None`` (off). Narrow stripes
#   and bands hundreds of pixels wide go, the smooth gradient (polynomial of
#   ``gradient_degree``, 2 for "auto") and objects stay. Without it, the log hints at
#   visible banding and names the direction.
remove_banding: str | None = None

#   Remove large-scale gradients (moon, light pollution, rings and blotches
#   of flats that do not quite match), automatically like Siril's
#   background extraction: the sky between stars and objects is sampled on
#   a grid and a smooth model subtracted per filter.
#   ``remove_gradient``: "auto" (default; skipped for a filter when objects
#   cover more than 70 % of the sky, the log then says so), True (always)
#   or False. ``gradient_method``: "rbf" (default; thin-plate spline as
#   Siril's RBF, follows flat rings), "polynomial" (smooth gradients only)
#   or "background2d" (follows smaller structures, also parts of large
#   objects; ``gradient_box`` in pixels, default 1/8 of the shorter side).
#   ``gradient_smoothing`` (rbf) and ``gradient_degree`` (polynomial) are
#   chosen from the data with "auto"; the log lists the choice per filter
#   (``gradient``). The faint outer parts of a nebula that fills much of
#   the field cannot be told from a gradient and get weaker: set
#   remove_gradient = False then. Better flats (same night, same camera
#   position) remove the cause of flat rings.
remove_gradient: bool | str = "auto"
gradient_method: str = "rbf"
gradient_smoothing: float | str = "auto"
gradient_degree: int | str = "auto"
gradient_box: int | None = None

#   White balance so that the average star is neutral (broadband palettes).
star_color_calibration: bool = False

#   Or fixed channel factors, e.g. {"R": 0.8, "G": 1.0, "B": 1.4}
#   (``None`` = 1, or the star calibration).
channel_factors: dict | None = None

############################################################################
#                                 Stretch                                  #
############################################################################
#   "auto" (midtone transfer: sky at ``target_background``), "asinh",
#   "linear".
stretch: str = "auto"

#   One stretch for all channels (keeps broadband colours) or one per
#   channel (narrowband). ``None`` = by palette.
linked_stretch: bool | None = None

#   Brightness of the sky after the stretch (0.1 dark ... 0.3 bright).
target_background: float = 0.25

#   Black point at sky - shadows_sigma x noise; white point percentile.
shadows_sigma: float = 2.8
highlight_percentile: float = 99.995

#   Colour saturation (1 = unchanged).
saturation: float = 1.0

#   Green noise removal (SCNR, as Siril "Remove Green Noise"): ``None`` (off),
#   "average_neutral" (Siril default, G = min(G, (R+B)/2)), "maximum_neutral",
#   "maximum_mask" or "additive_mask" (the mask methods use
#   ``green_noise_amount`` 0 ... 1). ``green_noise_preserve_lightness`` keeps
#   the brightness. Removes green casts and green noise in RGB images; in
#   SHO / HOO images (Halpha in green) it turns green into gold.
green_noise_removal: str | None = None
green_noise_amount: float = 1.0
green_noise_preserve_lightness: bool = True

############################################################################
#                                  Output                                  #
############################################################################
#   Any of "tiff" (16 bit), "png", "jpeg".
formats: list[str] = ["tiff", "png", "jpeg"]

############################################################################
#                               Libraries                                  #
############################################################################

import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

from astropy import log
from astropy.io import fits

log.setLevel("ERROR")

from ost_photometry import terminal_output
from ost_photometry.imaging import (
    ColorSettings,
    compose,
    stacks_from_directory,
    write_images,
)
from ost_photometry.archive.cache import safe_name

############################################################################
#                                  Main                                    #
############################################################################


def color_settings() -> ColorSettings:
    return ColorSettings(
        palette=palette, custom_mix=custom_mix, luminance=luminance,
        luminance_weight=luminance_weight,
        neutralize_background=neutralize_background,
        crop_to_common_field=crop_to_common_field,
        cosmetic_correction=cosmetic_correction, remove_banding=remove_banding,
        remove_gradient=remove_gradient, gradient_method=gradient_method,
        gradient_degree=gradient_degree, gradient_smoothing=gradient_smoothing,
        gradient_box=gradient_box,
        star_color_calibration=star_color_calibration, channel_factors=channel_factors,
        stretch=stretch, linked_stretch=linked_stretch,
        target_background=target_background, shadows_sigma=shadows_sigma,
        highlight_percentile=highlight_percentile, saturation=saturation,
        green_noise_removal=green_noise_removal, green_noise_amount=green_noise_amount,
        green_noise_preserve_lightness=green_noise_preserve_lightness,
    )


if __name__ == "__main__":
    start_time = time.time()
    terminal_output.print_header("Astro imaging 3/3: colour composite")
    source = Path(stacks_dir).expanduser()
    stacks = stacks_from_directory(source)
    if not stacks:
        terminal_output.print_to_terminal(
            f"No combined_filter_*.fit in {source}. Run 1_reduce_and_stack.py first.",
            style_name="FAIL")
        raise SystemExit(1)
    terminal_output.print_section("Composite")
    terminal_output.print_to_terminal(f"Stacks: {', '.join(sorted(stacks))}", indent=2)
    result = compose(stacks, color_settings())
    stem = name or str(fits.getheader(next(iter(stacks.values()))).get("OBJECT", "") or "image")
    target_dir = Path(output_dir).expanduser() if output_dir else source / "color"
    files = write_images(result, target_dir / f"{safe_name(stem)}_{result.palette.name}",
                         formats=formats)

    mix = "; ".join(f"{ch}=" + "+".join(f"{w:g}x{f}" for f, w in weights.items())
                    for ch, weights in result.palette.mix.items())
    terminal_output.print_to_terminal(
        f"Palette: {result.palette.name} ({mix}"
        + (f"; L={result.palette.luminance}" if result.palette.luminance else "") + ")",
        indent=2)
    terminal_output.print_to_terminal(
        f"Factors: {result.log['channel_factors']}"
        + (f" from {result.log['calibration_stars']} stars"
           if "calibration_stars" in result.log else ""),
        indent=2)
    if "hint" in result.log:
        terminal_output.print_to_terminal(
            f"Hint: {result.log['hint']}", indent=2, style_name="WARNING")
    terminal_output.print_done(
        start_time, {f"Image {i + 1}": path for i, path in enumerate(files)})
