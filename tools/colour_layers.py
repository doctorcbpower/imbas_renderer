#!/usr/bin/env python3
"""Colour the grids written by `imbas_renderer -layers` into a PNG.

Two styles:

  density    one colormap over log10 surface density
  composite  hue from the mass-weighted quantity (log10 velocity dispersion,
             or log10 temperature for gas), brightness from log10 surface
             density

--overlay adds more layers on top in linear light, for example the stars of a
gas image.  Name a layer of the same file, or FILE:LAYER to take it from a
second grid file (useful when the layers need different neighbour counts).

Surface densities are physical Msun/kpc^2 when the grid file carries the
snapshot units, otherwise code units.  Pass fixed --density-range and
--q-range values to give several images the same scale; without them the
density range stored by a camera path is used, or else percentiles of this
image, and the limits are printed.

Needs numpy, h5py and matplotlib.
"""

import argparse
import sys

import h5py
import numpy as np
from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.image import imsave

MSUN_G = 1.989e33
KPC_CM = 3.085678e21

# Hue map for the composite style.  Every colour is bright, so that brightness
# comes from the surface density alone: a map with a dark end would turn cold
# structures such as subhaloes into holes.
HUES = LinearSegmentedColormap.from_list("hues", [
    (0.22, 0.36, 1.00),     # low:  blue
    (0.20, 0.72, 1.00),
    (0.55, 0.92, 0.92),
    (1.00, 0.86, 0.55),
    (1.00, 0.58, 0.25),
    (1.00, 0.32, 0.22),     # high: red
])


def surface_density_factor(attrs):
    """Factor from code mass per code length^2 to physical Msun/kpc^2."""
    # 1/h in masses and lengths (1 for SWIFT); older grid files call it HubbleParam
    h = float(attrs["h_in_units"] if "h_in_units" in attrs else attrs["HubbleParam"])
    a = float(attrs["Time"])
    length = float(attrs["UnitLength_in_cm"])
    mass = float(attrs["UnitMass_in_g"])
    if h <= 0 or length <= 0 or mass <= 0:
        return 1.0, "code units"
    msun = mass / MSUN_G / h
    kpc = length / KPC_CM * a / h
    return msun / kpc**2, "Msun/kpc^2"


def downsample(grid, n):
    """Average n x n blocks (linear quantities only)."""
    if n == 1:
        return grid
    ny, nx = (grid.shape[0] // n) * n, (grid.shape[1] // n) * n
    g = grid[:ny, :nx]
    return g.reshape(ny // n, n, nx // n, n).mean(axis=(1, 3))


def stretch(values, limits):
    lo, hi = limits
    return np.clip((values - lo) / (hi - lo), 0.0, 1.0)


GEOMETRY_ATTRS = ("centre", "width", "height", "spin", "tilt")


def read_layer(path, layer, supersample):
    """Grids and unit factor of one layer, downsampled by `supersample`."""
    with h5py.File(path, "r") as f:
        if layer not in f:
            sys.exit(f"no layer '{layer}' in {path}; "
                     f"available: {', '.join(f.keys())}")
        mass = f[layer]["mass"][:].astype(np.float64)
        mass_q = f[layer]["mass_q"][:].astype(np.float64)
        quantity = f[layer].attrs["quantity"]
        if isinstance(quantity, bytes):
            quantity = quantity.decode()
        factor, unit = surface_density_factor(f.attrs)
        data = dict(
            path=path, layer=layer, quantity=quantity, factor=factor,
            mass=downsample(mass, max(supersample, 1)),
            mass_q=downsample(mass_q, max(supersample, 1)),
            file_range=(f.attrs["density_range"]
                        if "density_range" in f.attrs else None),
            geometry={k: np.atleast_1d(f.attrs[k]) for k in GEOMETRY_ATTRS
                      if k in f.attrs})
    return data


def shade(data, style, density_range, q_range, cmap, gamma):
    """Colour one layer.  Returns (rgb, filled mask, density_range, q_range)."""
    mass, mass_q = data["mass"], data["mass_q"]
    filled = mass > 0
    if density_range is None:
        density_range = data["file_range"]
    if not filled.any():
        return np.zeros(mass.shape + (3,)), filled, density_range, q_range

    log_sigma = np.full(mass.shape, -np.inf)
    log_sigma[filled] = np.log10(mass[filled] * data["factor"])
    if density_range is None:
        density_range = np.percentile(log_sigma[filled], [2.0, 99.98])
    level = stretch(np.where(filled, log_sigma, density_range[0]), density_range)

    if style == "density":
        rgb = colormaps[cmap or "magma"](level)[..., :3]
    else:
        if data["quantity"] == "none":
            sys.exit("this layer has no second quantity; use --style density")
        q = np.zeros(mass.shape)
        q[filled] = mass_q[filled] / mass[filled]
        if q_range is None:
            # weight the percentiles by mass so empty outskirts do not set them
            order = np.argsort(q[filled])
            cum = np.cumsum(mass[filled][order])
            q_range = np.interp([0.02, 0.995], cum / cum[-1], q[filled][order])
        hues = colormaps[cmap] if cmap else HUES
        hue = hues(stretch(q, q_range))[..., :3]
        rgb = hue * (level ** gamma)[..., None]
        # let the densest cores run towards white
        core = np.clip((level - 0.82) / 0.18, 0.0, 1.0)[..., None] ** 2
        rgb = rgb + core * (1.0 - rgb)
    return rgb, filled, density_range, q_range


def check_same_view(base, other):
    """An overlay only makes sense if it looks at the same place."""
    if base["mass"].shape != other["mass"].shape:
        sys.exit(f"overlay {other['path']}:{other['layer']} has a different "
                 f"image size {other['mass'].shape} (base {base['mass'].shape})")
    for key in GEOMETRY_ATTRS:
        if key in base["geometry"] and key in other["geometry"] and not np.allclose(
                base["geometry"][key], other["geometry"][key], rtol=1e-6, atol=1e-9):
            sys.exit(f"overlay {other['path']}:{other['layer']} was rendered "
                     f"with a different {key}: {other['geometry'][key]} "
                     f"(base {base['geometry'][key]})")


def colour(path, layer="dm", style="composite", density_range=None,
           q_range=None, cmap=None, gamma=1.3, supersample=1, overlays=()):
    """Colour one grid file.

    Returns (rgb, density_range, q_range), where rgb is an (ny, nx, 3) array in
    [0, 1] ready to save and the ranges are those actually used.  A density
    range stored in the file (from a camera path) applies when none is given.

    Each overlay is a dict with keys layer, path (None: the same file), cmap,
    density_range (None: the base layer's) and gain.  Overlays are shaded in the
    density style and added to the base image in linear light.
    """
    base = read_layer(path, layer, supersample)
    rgb, filled, density_range, q_range = shade(
        base, style, density_range, q_range, cmap, gamma)

    for ov in overlays:
        other = read_layer(ov.get("path") or path, ov["layer"], supersample)
        check_same_view(base, other)
        o_rgb, o_filled, _, _ = shade(
            other, "density", ov.get("density_range") or density_range, None,
            ov.get("cmap") or "afmhot", 1.0)
        rgb = rgb + ov.get("gain", 1.0) * o_rgb
        filled = filled | o_filled

    # dither before 8-bit quantisation to avoid banding in smooth gradients
    noise = np.random.default_rng(1).uniform(-0.5, 0.5, rgb.shape) / 255.0
    noise[~filled] = 0.0
    return np.clip(rgb + noise, 0.0, 1.0), density_range, q_range


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("grids", help="HDF5 file written with -layers")
    ap.add_argument("-o", "--output", required=True, help="output PNG")
    ap.add_argument("--layer", default="dm", help="gas, dm, stars, ... (default dm)")
    ap.add_argument("--style", choices=("density", "composite"), default="composite")
    ap.add_argument("--density-range", nargs=2, type=float, metavar=("LO", "HI"),
                    help="log10 surface density limits")
    ap.add_argument("--q-range", nargs=2, type=float, metavar=("LO", "HI"),
                    help="log10 quantity limits (composite style)")
    ap.add_argument("--cmap", help="matplotlib colormap (default magma for "
                    "density, a built-in all-bright map for composite)")
    ap.add_argument("--gamma", type=float, default=1.3,
                    help="brightness exponent in composite style (default 1.3)")
    ap.add_argument("--supersample", type=int, default=1,
                    help="average NxN grid cells into each pixel")
    ap.add_argument("--overlay", action="append", default=[], metavar="[FILE:]LAYER",
                    help="add another layer on top, in linear light (repeatable); "
                    "FILE is a second grid file, which must show the same view")
    ap.add_argument("--overlay-cmap", default="afmhot",
                    help="colormap of the overlays (default afmhot)")
    ap.add_argument("--overlay-range", nargs=2, type=float, metavar=("LO", "HI"),
                    help="log10 surface density limits of the overlays "
                    "(default: those of the base layer)")
    ap.add_argument("--overlay-gain", type=float, default=1.0,
                    help="brightness of the overlays (default 1)")
    args = ap.parse_args()

    overlays = []
    for spec in args.overlay:
        other, _, layer = spec.rpartition(":")
        overlays.append(dict(path=other or None, layer=layer,
                             cmap=args.overlay_cmap, gain=args.overlay_gain,
                             density_range=args.overlay_range))

    rgb, d_range, q_range = colour(
        args.grids, args.layer, args.style, args.density_range, args.q_range,
        args.cmap, args.gamma, args.supersample, overlays)
    if d_range is not None:
        print(f"log10 surface density limits: {d_range[0]:.3f} {d_range[1]:.3f}")
    if args.style == "composite" and q_range is not None:
        print(f"colour quantity limits: {q_range[0]:.3f} {q_range[1]:.3f}")
    imsave(args.output, rgb)
    print(f"wrote {args.output} ({rgb.shape[1]} x {rgb.shape[0]})")


if __name__ == "__main__":
    main()
