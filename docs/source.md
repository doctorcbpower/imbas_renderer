# Source files and tools

## Source file overview

| File | Purpose |
|------|---------|
| `render_image.c` | Main entry point and render loop — configuration, orchestration, rotation/zoom logic |
| `args.c` | CLI argument struct (`cli_args_t`), defaults, and parser |
| `config.c` | YAML configuration file loader; merges into `cli_args_t` |
| `load_particles.c` | Snapshot header reading, particle I/O, ID-matched interpolation between snapshots (linear and Catmull-Rom) and velocity extrapolation from one snapshot |
| `compute_smoothing.c` | Adaptive smoothing length computation; wraps the `KERNEL_SMOOTHING` ifdef |
| `postprocess.c` | Per-frame density map post-processing: noise floor zeroing |
| `io.c` | Low-level HDF5 and Gadget binary snapshot reader |
| `find_neighbours.c` | Smoothing length computation — O(N) density-grid estimator and exact KNN; disk caching |
| `flat_kd_tree.h` | Header-only flat-array kd-tree for exact KNN search, including a search that returns neighbour indices |
| `deposit_sph_2d.c` | Direct 2D SPH kernel projection (separate translation unit for compiler inlining) |
| `smooth_to_mesh.c` | Density field construction — SPH 2D deposit or tiled CIC 3D deposit + projection |
| `kernels.c` | Cubic spline kernel and 2D projected kernel; lookup tables |
| `colormap.c` | Colour palettes, opacity transfer functions, `render_config_t` pipeline |
| `select_particles.c` | View-volume selection and particle type masking |
| `make_tree.c` | Octree construction for spatial indexing |
| `walk_tree.c` | Octree traversal functions |
| `split_across_tasks.c` | MPI x-slab decomposition |
| `header.c` | Global state definitions (ThisTask, NTask, slab boundaries) |
| `layers.c` | Layers mode: physical-quantity grids with per-type adaptive smoothing, SWIFT and Arepo input, camera paths |
| `write_to_ppm.c` | PNG output with colormap, opacity, and background compositing |

### Header files

The headers are split into focused modules to minimise recompilation when individual interfaces change:

| Header | Contents |
|--------|---------|
| `args.h` | `cli_args_t` struct, `cli_args_default()`, `parse_args()` |
| `config.h` | `load_yaml_config()` — reads a YAML file into `cli_args_t` |
| `load_particles.h` | `load_snapshot_header()`, `load_particles()` |
| `compute_smoothing.h` | `compute_smoothing_lengths()` |
| `postprocess.h` | `postprocess_frame()`, `NOISE_FLOOR_FRACTION` |
| `types.h` | All POD structs and constants (`sim_info`, tree nodes, `ngb_buf_t`, `deposit_particle_t`, `pixel_t`, etc.) |
| `globals.h` | `extern` globals only (`ThisTask`, `NTask`, `slab_x_lo/hi`, `SnapFormat`) |
| `tree.h` | Octree build and walk function prototypes |
| `kernels.h` | SPH kernel function prototypes |
| `io.h` | Snapshot reader prototypes (`read_particles_from_hdf5()` can also read velocities); `sim_info_alloc/free`; `ngb_buf_alloc/free` |
| `render.h` | Rendering pipeline prototypes (`smooth_to_mesh`, `deposit_sph_2d`, `write_to_png_ex`, etc.) |
| `colormap.h` | `render_config_t`, palette and opacity enums, colormap API |
| `layers.h` | `render_layers()` — entry point of layers mode |
| `header.h` | Compatibility umbrella — includes all of the above; existing code using `#include "header.h"` continues to work unchanged |

## Tools

| File | Purpose |
|------|---------|
| `tools/render_sequence.sh` | Renders interpolated animations across a list of snapshots; see [tools/README.md](../tools/README.md) |
| `tools/snapshots.txt` | Example snapshot list for `render_sequence.sh` |
| `tools/colour_layers.py` | Colours the grids written by layers mode, as density or density with a second quantity as hue; `--overlay` adds layers on top |
| `tools/render_flight.py` | Renders a layers-mode camera path in chunks, colours the frames in parallel and encodes the movie |
| `tools/make_camera.py` | Writes a looping rotate-and-zoom camera path |
| `tools/tune_colours.ipynb` | Notebook with sliders for the colour limits of layers-mode grids |
| `tools/get_snap_dt.py` | Computes `snap_dt` for `-interp_frac` velocity extrapolation. It assumes the Gadget/Arepo velocity convention (stored = peculiar / sqrt(a)); SWIFT stores peculiar velocities, so check the units before using it with SWIFT |

[Back to the main README](../README.md)
