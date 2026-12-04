# Usage


```
./imbas_renderer [-config <file.yaml>] -input <snapshot> -output <prefix> [options]
```

## Configuration files

All parameters can be set in a YAML file and overridden on the command line. This is the recommended workflow for repeated or complex renders — keep a per-project YAML file and override individual values as needed without editing it.

```bash
# Use a YAML file alone
./imbas_renderer -config cluster_run.yaml

# YAML baseline with a CLI override (CLI always wins)
./imbas_renderer -config cluster_run.yaml -itmax 1 -output debug/frame
```

**Precedence order:** compiled defaults → YAML file → command-line flags.

Unknown options, bad values, missing snapshots and a config file that cannot be read stop the run with a non-zero exit status before particles are loaded. Each run writes its resolved settings to `<output>.params.yml` (`<layers file>.params.yml` in layers mode), which `-config` accepts.

Every YAML key is the CLI flag name without the leading `-`. A fully annotated template is provided in `config.yml`. A minimal example:

```yaml
input:       snapshot_122
output:      frames/frame
isHDF5:      true
xc:          56.18
yc:          43.35
zc:          49.13
lbox:        0.2
dark_matter: true
scene:       cluster
itmax:       36
rot_dangle:  10.0
rot_axis:    "0,1,0"
lock_levels: true
fast_smooth: true
sph_cache:   snap122.hcache
```

---

## Required

| Flag | Description |
|------|-------------|
| `-input <file>` | Snapshot root path (without `.hdf5` extension) |
| `-output <file>` | Output image filename root |
| `-lbox <val>` | Side length of view volume (optional with `-camera`) |

## Large snapshots

HDF5 snapshots are read in chunks, and only particles of the requested types inside the view are kept, so memory scales with what is drawn: about 16 bytes per kept particle (28 with rotation). Split snapshots (`<root>.N.hdf5`, including SWIFT's with a virtual `<root>.hdf5`) are read from the parts. `-subsample` is applied while reading. Snapshot interpolation and Gadget binary input still load whole snapshots.

## Run control

| Flag | Description |
|------|-------------|
| `-image_size nx,ny` | Image size in pixels (default: `IMAGE_DIMENSIONX/Y` at compile time; 1920,1080 in layers mode) |
| `-subsample <N>` | Keep every Nth particle, for quick previews; colour levels from a preview do not carry over to a full render. Not in layers mode |
| `-dry_run` | Check settings and input files, print them, and stop |

## Particle selection

| Flag | Description |
|------|-------------|
| `-isHDF5` | HDF5 input format (default: Gadget binary) |
| `-dark_matter` | Render type 1 particles (default) |
| `-gas` | Render type 0 particles |
| `-stars` | Render type 4 particles |
| `-all_types` | Render all particle types |
| `-ptype <N>` | Keep particle type N (repeatable) |

The first type you request replaces the default (dark matter); further requests add to it, in any order. All selected particles are deposited with equal weight.

## View volume

| Flag | Description |
|------|-------------|
| `-xc <val>` | X centre of view volume |
| `-yc <val>` | Y centre of view volume |
| `-zc <val>` | Z centre of view volume |
| `-lbox <val>` | Side length of view volume (same units as snapshot) |

## Colour and opacity

| Flag | Description |
|------|-------------|
| `-colormap <n>` | Palette: `viridis` `magma` `inferno` `plasma` `hot` `fire` `ice` `grayscale` `coolwarm` `custom` |
| `-reverse_colormap` | Reverse the palette |
| `-bg_color R,G,B[,A]` | Background colour in [0,1] (default `0,0,0,1`) |
| `-opacity <val>` | Global opacity multiplier 0–1 (default 1) |
| `-opacity_func <n>` | Transfer function: `flat` `linear` `sqrt` `power` `log` `threshold` |
| `-opacity_gamma <val>` | Exponent for `power` function |
| `-opacity_threshold <val>` | Cutoff for `threshold` function |

## Density scaling

| Flag | Description |
|------|-------------|
| `-auto_pct_lo <val>` | Low clip percentile 0–1 (default 0.10) |
| `-auto_pct_hi <val>` | High clip percentile 0–1 (default 1.0) |
| `-no_auto_levels` | Use fixed vmin/vmax instead of auto-levelling |
| `-vmin <val>` | Lower density clip in log10 units (with `-no_auto_levels`) |
| `-vmax <val>` | Upper density clip in log10 units (with `-no_auto_levels`) |
| `-linear_scale` | Use linear density scaling instead of log10 |

## Scene presets

| Flag | Description |
|------|-------------|
| `-scene cluster` | Magma colormap, sqrt opacity, 5% low clip — good for galaxy clusters |
| `-scene scattered` | Plasma colormap, flat opacity, 10% low clip — good for sparse distributions |
| `-scene filament` | Inferno colormap, power γ=0.5 opacity, 2% low clip — good for cosmic web |

## Animation

| Flag | Description |
|------|-------------|
| `-itmax <N>` | Render N frames with fixed view volume |
| `-zoom <N>` | Render N frames, shrinking the box each frame |
| `-zoom_factor <f>` | Multiply box side by f per zoom frame, 0 < f < 1 (default 0.5) |
| `-rot_dangle <deg>` | Rotate view by this many degrees per frame |
| `-rot_axis x,y,z` | Rotation axis (default `0,0,1`) |
| `-lock_levels` | Auto-level on frame 0, lock vmin/vmax for all subsequent frames |

Output frames are named `<prefix>.NNNN.png`.

## SPH kernel smoothing (requires `-DKERNEL_SMOOTHING`)

| Flag | Description |
|------|-------------|
| `-fast_smooth` | O(N) grid-based h estimator (sub-second) instead of exact KNN (~160s) |
| `-sph_cache <file>` | Cache smoothing lengths; reloaded if particle count and parameters match |
| `-num_ngb <N>` | Target neighbour count for smoothing length (default 32) |
| `-sph_eta <val>` | h = eta × dist_to_Nth_neighbour (default 1.2; larger = smoother) |
| `-ngrid_z <N>` | Depth of 3D density grid for CIC mode (default = image width) |

## Custom colourmap

Pass a text file via `-colormap_file <path>` together with `-colormap custom`. Each line holds four numbers, `position r g b`, with every value between 0 and 1 and positions increasing; the colour is interpolated linearly between stops. Lines starting with `#` are ignored, and at least two stops are needed.

```
0.00 0.000 0.000 0.000
0.40 0.055 0.140 0.330
0.70 0.560 0.270 0.560
1.00 1.000 0.975 0.900
```

[Back to the main README](../README.md)
