![Imbas Banner](imbas_banner.jpg)

Imbas (n.) /'imbəs/ — Old Irish for "inspiration" - is a rendering engine for transforming raw astrophysical simulation data into high-fidelity visual maps. It reads particle snapshots in Gadget binary or HDF5 format (e.g. GADGET4, SWIFT, Arepo) and produces PNG images with full control over colourmap, opacity, density scaling, and SPH kernel smoothing. It supports single-frame renders, zoom sequences, and rotation animations, as well as interpolations between frames. It is parallelised with OpenMP and optionally MPI.

![Dark matter halo rendered with layers mode](images/halo_layers_composite.jpg)

*Dark matter in a halo from a cosmological zoom simulation at z = 0, rendered with [layers mode](#layers-mode-physical-quantities). Brightness shows projected surface density and hue the local velocity dispersion, from blue (low) to red (high); the densest centre tends to white.*

---

## Features

- **CIC and SPH deposit modes** — cloud-in-cell for speed, or kernel-smoothed SPH projection for publication-quality images
- **Tiled CIC deposit** — processes large images (4K, 8K) in horizontal strips, keeping peak RAM under 300 MB regardless of output resolution
- **O(N) smoothing length estimator** (`-fast_smooth`) — replaces ~160s exact KNN search with a sub-second density-grid estimate; smoothing lengths are cached to disk
- **Direct 2D SPH projection** — projects particles straight onto the image plane using the analytically integrated cubic spline kernel, bypassing the 3D grid entirely
- **10 built-in colourmap palettes** — viridis, magma, inferno, plasma, hot, fire, ice, grayscale, coolwarm, custom
- **6 opacity transfer functions** — flat, linear, sqrt, power, log, threshold
- **Auto-levelling** — percentile-based vmin/vmax with optional frame-to-frame locking for animations
- **Scene presets** — cluster, scattered, filament
- **Animation support** — zoom sequences and rotation sequences with Rodrigues rotation
- **Snapshot interpolation** — particles matched by ID between 2, 3 or 4 snapshots, moving in straight lines or Catmull-Rom curves
- **Layers mode** — writes physical grids (mass surface density, plus temperature for gas or velocity dispersion for dark matter and stars) with per-type adaptive smoothing, for TNG-style colouring in Python, including camera-path movies; reads Gadget, Arepo and SWIFT snapshots
- **Multi-particle-type support** — gas, dark matter, stars, or any bitmask combination
- **OpenMP parallelism** — deposit and neighbour search scale across all available cores
- **MPI parallelism** — each task reads a share of the particles and the images are summed (kernel-smoothing builds redistribute into x-slabs first)

---

## Dependencies

| Library | Purpose |
|---------|---------|
| libpng | PNG output |
| libhdf5 | HDF5 snapshot reading |
| libz | zlib compression (HDF5 dependency) |
| libyaml | YAML configuration file parsing |
| OpenMP | Shared-memory parallelism (optional) |
| MPI | Distributed-memory parallelism (optional) |
| Python 3 with numpy, h5py, matplotlib | `tools/colour_layers.py` and `tools/render_flight.py` (optional) |
| ffmpeg | Encoding movies (optional) |

On macOS with Homebrew: `brew install gcc hdf5 libpng libyaml`

---

## Building

Choose your machine with `SYSTEM`, then build (the binary is `imbas_renderer`):

```bash
make clean && make
# or override on the command line without editing anything
make clean && make SYSTEM=Setonix
```

### Machine files

Each machine has a file in `config/`, picked by `SYSTEM` (case is ignored). `SYSTEM` is set in `Config.mk` and defaults to `MacBook`.

| File | Machine |
|------|---------|
| `config/macbook.mk` | Apple Silicon Mac, Homebrew in `/opt/homebrew` |
| `config/macpro.mk` | Intel Mac, Homebrew in `/usr/local` |
| `config/setonix.mk` | Setonix (Pawsey) |
| `config/ozstar.mk` | OzSTAR |

A machine file sets the include directory, library directory and link flags for libpng, HDF5 and libyaml (`PNG_*`, `HDF5_*`, `YAML_*`). It may also set `CC` or `MPICC`, or add to `CFLAGS`, `LDFLAGS` and `LDLIBS`. To add a machine, copy the closest file to `config/<name>.mk` and build with `make SYSTEM=<name>`. Machine files can also live elsewhere: `make CONFIG_DIR=/path/to/dir SYSTEM=<name>`.

`Config.mk` holds the options that do not depend on the machine (image size, deposit mode, OpenMP and MPI). Keep comments off its `ENABLE_OPENMP` and `ENABLE_MPI` lines.

The Mac files default the compiler to Homebrew `gcc-15` (also under `mpicc`), because Apple clang does not accept `-fopenmp`; set `CC` to use a different one. Run `make print-config` to see what will be used, and `make clean` after changing machine.

On `Setonix` and `OzSTAR` the library locations can be overridden with `PNG_HOME`, `YAML_HOME` and `HDF5_HOME`.

### Running on Setonix

`scripts/setonix/` holds a build script and Slurm job scripts. Check the module names and library paths before first use.

```bash
PNG_HOME=$MYSOFTWARE scripts/setonix/build.sh
sbatch --account=<project> scripts/setonix/render_image.sbatch my.yml
```

For a snapshot sequence, find the colour levels once, then render the intervals as a job array (here 4 snapshots, so intervals 0-2):

```bash
sbatch --account=<project> scripts/setonix/render_sequence.sbatch base.yml snapshots.txt frames --probe-only
sbatch --account=<project> --dependency=afterok:<jobid> --array=0-2 \
    scripts/setonix/render_sequence.sbatch base.yml snapshots.txt frames
```

For a layers-mode camera path (Python with numpy, h5py and matplotlib; set `VENV` to a virtual environment):

```bash
sbatch --account=<project> --export=ALL,VENV=$MYSOFTWARE/venv scripts/setonix/render_flight.sbatch \
    camera.txt flight -- -isHDF5 -dark_matter -xc 28.47 -yc 23.90 -zc 23.38 -input snap_062
```

For one large layers-mode image of a snapshot, with colouring (Python as above):

```bash
sbatch --account=<project> --export=ALL,SNAP=/path/to/snap_0125/snap_0125 \
    scripts/setonix/render_layers.sbatch
```

The defaults suit a 512³ run. The comments at the top of the script give the settings for 2048³ and for zooming on one object. Layers mode runs as a single task, holds at most 2×10⁹ particles per type, and reads the whole snapshot for any view, so memory is set by the slab thickness and run time partly by disk speed.

### Compile-time options

Set these as `OPT += ...` lines in `Config.mk`, or copy it to your own file and build with `make CONFIG=my.mk`. Passing `OPT=...` on the command line replaces every line in `Config.mk`, so it must list all the options you need.

| Flag | Description |
|------|-------------|
| `-DCIC` | Cloud-in-cell deposit (default, fast) |
| `-DKERNEL_SMOOTHING` | SPH kernel deposit (slower, smoother) |
| `-DNONPERIODIC` | Affects only the unused 3-D SPH deposit; particles are always clipped at the image edges |
| `-DENABLE_OPENMP` | Enable OpenMP threading |
| `-DENABLE_MPI` | Enable MPI for distributed runs |
| `-DLONG_IDS` | 64-bit particle IDs |
| `-DMAX_H_VOXELS=N` | Max kernel radius in pixels at 768px reference (default 8) |
| `-DMAX_H_DEPOSIT_PX=N` | Hard pixel cap applied during SPH deposit (default 8) |
| `-DMIN_RHO_FRAC=f` | Skip particles below this fraction of mean density (default 0.1) |
| `-DIMAGE_DIMENSIONX=N` | Output image width in pixels (default 768) |
| `-DIMAGE_DIMENSIONY=N` | Output image height in pixels (default 768) |
| `-DCIC_STRIP_HEIGHT=N` | CIC strip height in rows (default 64); set to 0 for original monolithic allocation |

### Compiler flags

`-O3 -ffast-math` is already in the Makefile's `CFLAGS`. It gives a 20–40% speedup on the deposit inner loops by enabling vectorisation and floating-point reassociation, at the price of small floating-point differences, which are far below anything visible in an image.

---

## Usage

```
./imbas_renderer [-config <file.yaml>] -input <snapshot> -output <prefix> [options]
```

### Configuration files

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

### Required

| Flag | Description |
|------|-------------|
| `-input <file>` | Snapshot root path (without `.hdf5` extension) |
| `-output <file>` | Output image filename root |
| `-lbox <val>` | Side length of view volume (optional with `-camera`) |

### Large snapshots

HDF5 snapshots are read in chunks, and only particles of the requested types inside the view are kept, so memory scales with what is drawn: about 16 bytes per kept particle (28 with rotation). Split snapshots (`<root>.N.hdf5`, including SWIFT's with a virtual `<root>.hdf5`) are read from the parts. `-subsample` is applied while reading. Snapshot interpolation and Gadget binary input still load whole snapshots.

### Run control

| Flag | Description |
|------|-------------|
| `-image_size nx,ny` | Image size in pixels (default: `IMAGE_DIMENSIONX/Y` at compile time; 1920,1080 in layers mode) |
| `-subsample <N>` | Keep every Nth particle, for quick previews; colour levels from a preview do not carry over to a full render. Not in layers mode |
| `-dry_run` | Check settings and input files, print them, and stop |

### Particle selection

| Flag | Description |
|------|-------------|
| `-isHDF5` | HDF5 input format (default: Gadget binary) |
| `-dark_matter` | Render type 1 particles (default) |
| `-gas` | Render type 0 particles |
| `-stars` | Render type 4 particles |
| `-all_types` | Render all particle types |
| `-ptype <N>` | Keep particle type N (repeatable) |

The first type you request replaces the default (dark matter); further requests add to it, in any order. All selected particles are deposited with equal weight.

### View volume

| Flag | Description |
|------|-------------|
| `-xc <val>` | X centre of view volume |
| `-yc <val>` | Y centre of view volume |
| `-zc <val>` | Z centre of view volume |
| `-lbox <val>` | Side length of view volume (same units as snapshot) |

### Colour and opacity

| Flag | Description |
|------|-------------|
| `-colormap <n>` | Palette: `viridis` `magma` `inferno` `plasma` `hot` `fire` `ice` `grayscale` `coolwarm` `custom` |
| `-reverse_colormap` | Reverse the palette |
| `-bg_color R,G,B[,A]` | Background colour in [0,1] (default `0,0,0,1`) |
| `-opacity <val>` | Global opacity multiplier 0–1 (default 1) |
| `-opacity_func <n>` | Transfer function: `flat` `linear` `sqrt` `power` `log` `threshold` |
| `-opacity_gamma <val>` | Exponent for `power` function |
| `-opacity_threshold <val>` | Cutoff for `threshold` function |

### Density scaling

| Flag | Description |
|------|-------------|
| `-auto_pct_lo <val>` | Low clip percentile 0–1 (default 0.10) |
| `-auto_pct_hi <val>` | High clip percentile 0–1 (default 1.0) |
| `-no_auto_levels` | Use fixed vmin/vmax instead of auto-levelling |
| `-vmin <val>` | Lower density clip in log10 units (with `-no_auto_levels`) |
| `-vmax <val>` | Upper density clip in log10 units (with `-no_auto_levels`) |
| `-linear_scale` | Use linear density scaling instead of log10 |

### Scene presets

| Flag | Description |
|------|-------------|
| `-scene cluster` | Magma colormap, sqrt opacity, 5% low clip — good for galaxy clusters |
| `-scene scattered` | Plasma colormap, flat opacity, 10% low clip — good for sparse distributions |
| `-scene filament` | Inferno colormap, power γ=0.5 opacity, 2% low clip — good for cosmic web |

### Animation

| Flag | Description |
|------|-------------|
| `-itmax <N>` | Render N frames with fixed view volume |
| `-zoom <N>` | Render N frames, shrinking the box each frame |
| `-zoom_factor <f>` | Multiply box side by f per zoom frame, 0 < f < 1 (default 0.5) |
| `-rot_dangle <deg>` | Rotate view by this many degrees per frame |
| `-rot_axis x,y,z` | Rotation axis (default `0,0,1`) |
| `-lock_levels` | Auto-level on frame 0, lock vmin/vmax for all subsequent frames |

Output frames are named `<prefix>.NNNN.png`.

### SPH kernel smoothing (requires `-DKERNEL_SMOOTHING`)

| Flag | Description |
|------|-------------|
| `-fast_smooth` | O(N) grid-based h estimator (sub-second) instead of exact KNN (~160s) |
| `-sph_cache <file>` | Cache smoothing lengths; reloaded if particle count and parameters match |
| `-num_ngb <N>` | Target neighbour count for smoothing length (default 32) |
| `-sph_eta <val>` | h = eta × dist_to_Nth_neighbour (default 1.2; larger = smoother) |
| `-ngrid_z <N>` | Depth of 3D density grid for CIC mode (default = image width) |

---

## Examples

### Single cluster image

```bash
./imbas_renderer \
    -input snapshot_122 -output cluster \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.2 \
    -dark_matter -scene cluster \
    -fast_smooth -sph_cache snap122.hcache -itmax 1
```

### Large volume render

```bash
./imbas_renderer \
    -input snapshot_122 -output volume \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 1.0 \
    -dark_matter -colormap plasma \
    -auto_pct_lo 0.1 -auto_pct_hi 0.9999 -bg_color 0,0,0,1 \
    -fast_smooth -sph_cache snap122.hcache -itmax 1
```

### 4K or 8K movie frame (CIC mode)

Compile with the desired resolution and tiled strip support. Put the options in a file of their own, here `Config4k.mk`:

```makefile
OPT += -DCIC
OPT += -DCIC_STRIP_HEIGHT=64
OPT += -DIMAGE_DIMENSIONX=4096
OPT += -DIMAGE_DIMENSIONY=4096
```

```bash
make clean && make CONFIG=Config4k.mk
```

Then render:

```bash
./imbas_renderer \
    -input snapshot_122 -output frames_4k \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 1.0 \
    -dark_matter -colormap magma -ngrid_z 128 \
    -auto_pct_lo 0.1 -auto_pct_hi 0.9999 -bg_color 0,0,0,1 \
    -itmax 1
```

Peak RAM with `CIC_STRIP_HEIGHT=64`: 134 MB at 4K×4K×128, 268 MB at 8K×8K×128. Without tiling the equivalent monolithic grids would be 8 GB and 32 GB respectively.

### 36-frame rotation animation

```bash
./imbas_renderer \
    -input snapshot_122 -output frames \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.2 \
    -dark_matter -scene cluster \
    -fast_smooth -sph_cache snap122.hcache \
    -itmax 36 -rot_dangle 10 -rot_axis 0,1,0 -lock_levels

ffmpeg -framerate 24 -i frames.%04d.png -c:v libx264 -pix_fmt yuv420p rotation.mp4
```

### Zoom sequence

```bash
./imbas_renderer \
    -input snapshot_122 -output zoom \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 2.0 \
    -dark_matter -scene cluster \
    -fast_smooth -sph_cache snap122.hcache \
    -zoom 20 -zoom_factor 0.85 -lock_levels
```

---

## Layers mode (physical quantities)

`-layers out.hdf5` skips the colour pipeline and writes, for each selected particle type, the projected mass surface density and a second mass-weighted quantity: log10 temperature for gas, log10 local 3-D velocity dispersion for dark matter and stars. `tools/colour_layers.py` turns the grids into an image, so colours can be tuned without rendering again.

```bash
./imbas_renderer -isHDF5 -dark_matter -units 0 \
    -xc 28.4696 -yc 23.8995 -zc 23.3801 -lbox 0.2106 \
    -image_size 3840,2160 -spin 72 -tilt 21 -layer_ngb 24 \
    -input snap_062 -layers halo.hdf5

python3 tools/colour_layers.py halo.hdf5 --supersample 2 \
    --style density --density-range 4.4 7.9 -o halo.png
```

| Flag | Description |
|------|-------------|
| `-layers <file>` | Output grid file; enables the mode |
| `-image_size nx,ny` | Grid size (default 1920,1080); pixels are square and `-lbox` is the image width |
| `-depth <val>` | Line-of-sight depth (default `lbox`) |
| `-spin <deg>`, `-tilt <deg>` | Rotate about y, then about x |
| `-gas_support <F>` | Arepo gas kernel radius in cell radii (default 2.5, the temet value). Raise it to about 4 if the mesh shows through as stripes in voids |
| `-layer_ngb <N>` | Neighbours for smoothing and dispersion (default 32 for stars, 64 otherwise); fewer is sharper and noisier |
| `-sphere <radius>` | Keep a sphere about the centre instead of a depth slab |
| `-camera <file>` | Render one grid file per line of a camera path |
| `-frames first,last` | Render only these frames of the path |

The kernel support radius for gas is 1.83 times the SWIFT smoothing length when the file has one, else 2.5 cell radii when `Density` is present, else the distance to the 32nd neighbour. Other types use the distance to the N-th neighbour. These follow the [temet](https://github.com/dnelson/temet) conventions. No `-DKERNEL_SMOOTHING` build is needed.

`colour_layers.py --overlay` adds further layers on top in linear light, for example the stars over a gas image:

```bash
python3 tools/colour_layers.py gas_and_dm.hdf5 --layer gas --supersample 2 \
    --density-range 5.6 8.4 --q-range 2.5 4.1 --gamma 0.8 \
    --overlay stars.hdf5:stars --overlay-range 5.6 8.6 --overlay-gain 1.15 -o halo.png
```

An overlay is a layer of the same file (`--overlay stars`) or of a second one (`--overlay FILE:stars`), which is useful because `-layer_ngb` applies to every type in a run and a sparse stellar population wants fewer neighbours. The script refuses overlays rendered with a different image size, centre, width, spin or tilt. Overlays use `--overlay-cmap` (default `afmhot`) and, unless `--overlay-range` is given, the base layer's density limits. Camera-path movies do not support overlays.

Kernels wider than 16 pixels are deposited on coarser grids and interpolated up, so no kernel is capped and close-ups stay fast.

### Camera paths and movies

A camera file has one view per line; `#` starts a comment:

```
# frame  spin[deg]  tilt[deg]  width  [density_lo density_hi]
0        0.0        0.0        0.45   3.81  7.81
1        0.4        0.15       0.449  3.81  7.81
```

Particles and smoothing lengths are prepared once, and frame 7 is written to `<name>.0007.hdf5`. A depth slab would change as the camera turns and zooms, so a path uses a fixed sphere enclosing its widest view (override with `-sphere`, or ask for a slab with `-depth`). The optional last two columns are log10 surface density limits, which `colour_layers.py` uses unless given `--density-range`.

`tools/render_flight.py` renders a path in chunks, colours the frames in parallel, deletes the large grid files as it goes and encodes the movie with ffmpeg:

```bash
python3 tools/render_flight.py --renderer ./imbas_renderer --camera camera.txt \
    --outdir flight --styles density composite --q-range 1.05 1.70 -- \
    -isHDF5 -dark_matter -units 0 -xc 28.4696 -yc 23.8995 -zc 23.3801 \
    -image_size 3840,2160 -layer_ngb 24 -input snap_062
```

Frames already on disk are skipped, so an interrupted run resumes; delete the output directory after changing the view or colours. Give `--q-range` for composite movies, otherwise the hue limits come from the first frame.

Gadget/Arepo and SWIFT snapshots are both read. Units, the scale factor and the velocity convention come from the file, and a SWIFT snapshot split over files is read from its parts a few million particles at a time. A view reaching past half a box (a full-box image, say) includes periodic images, so kernels wrap across the box faces.

Limits: HDF5 only, one snapshot (no time interpolation), one MPI task (OpenMP is used). Stars are projected by mass: there are no photometric bands. `colour_layers.py` needs numpy, h5py and matplotlib.

---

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

---

## Tools

| File | Purpose |
|------|---------|
| `tools/render_sequence.sh` | Renders interpolated animations across a list of snapshots; see `tools/README.md` |
| `tools/snapshots.txt` | Example snapshot list for `render_sequence.sh` |
| `tools/colour_layers.py` | Colours the grids written by layers mode, as density or density with a second quantity as hue; `--overlay` adds layers on top |
| `tools/render_flight.py` | Renders a layers-mode camera path in chunks, colours the frames in parallel and encodes the movie |
| `tools/get_snap_dt.py` | Computes `snap_dt` for `-interp_frac` velocity extrapolation. It assumes the Gadget/Arepo velocity convention (stored = peculiar / sqrt(a)); SWIFT stores peculiar velocities, so check the units before using it with SWIFT |

---

## Performance notes

Timings measured on a 4-core Apple M2 with an earlier version of the code, before OpenMP was enabled in the default build. They have not been re-measured:

| Step | 768×768 | 4096×4096 |
|------|---------|-----------|
| HDF5 read + particle selection | ~4s | ~4s |
| `-fast_smooth` smoothing lengths | ~0.9s | ~0.9s |
| Smoothing length cache load | <0.1s | <0.1s |
| SPH 2D deposit (`-DKERNEL_SMOOTHING`) | ~15s | ~300s |
| CIC tiled deposit | ~3s | ~50s |
| PNG write | <0.1s | ~1s |

The SPH deposit is memory-bandwidth limited. For 4K/8K movies CIC mode is much faster, but it deposits each particle on only a couple of pixels, so it looks grainy wherever particles are sparse. For smooth images use the SPH deposit or layers mode.

Smoothing lengths are stable between frames of a rotation animation, so the cache (`-sph_cache`) eliminates the neighbour search cost entirely after the first frame.

### Layers mode timings

Measured on an 8-core Mac with 16 GB of memory, including reading the snapshot:

| Render | Particles used | Time |
|--------|----------------|------|
| Arepo halo, 3840×2160, 32 neighbours | 0.9 million | 1.6 s |
| Same, next frame of a camera path | — | about 0.4 s |
| SWIFT full-box slab, 4096×4096 | 32 million (with periodic images) | about 40 s, 2.1 GB peak |

### CIC strip memory usage

| Resolution | Depth | Strip height | Peak RAM per strip |
|-----------|-------|-------------|-------------------|
| 768×768 | 128 | 64 | 25 MB |
| 2048×2048 | 128 | 64 | 67 MB |
| 4096×4096 | 128 | 64 | 134 MB |
| 8192×8192 | 128 | 64 | 268 MB |
| 8192×8192 | 256 | 64 | 536 MB |

Use `-DCIC_STRIP_HEIGHT=128` for fewer passes at the cost of 2× more RAM per strip. Use `-DCIC_STRIP_HEIGHT=0` to disable tiling and restore the original monolithic allocation (only practical for small images).

---

## Smoothing length tuning (`-fast_smooth`)

The O(N) estimator deposits particles onto a 128³ density grid using CIC, applies a single box-smooth pass, then estimates `h` from the local density via trilinear interpolation. Particles whose local density falls below `MIN_RHO_FRAC` (default 0.1) times the volume mean are skipped, which suppresses isolated-dot and grid-boundary artefacts in void regions. Pixels that no kernel covers are left empty.

To adjust the density threshold:
- `-DMIN_RHO_FRAC=0.05` — keep more sparse particles (more structure visible in voids)
- `-DMIN_RHO_FRAC=0.2` — skip more sparse particles (cleaner, emptier background)

The smoothing length cap is expressed in physical units relative to a 768px reference width, keeping it consistent regardless of output resolution. At `lbox=1`, `MAX_H_VOXELS=8` gives `h_max = 8/768 ≈ 1% of lbox` whether rendering at 768px or 8192px.

---

## Custom colourmap

Pass a text file via `-colormap_file <path>` together with `-colormap custom`. Each line holds four numbers, `position r g b`, with every value between 0 and 1 and positions increasing; the colour is interpolated linearly between stops. Lines starting with `#` are ignored, and at least two stops are needed.

```
0.00 0.000 0.000 0.000
0.40 0.055 0.140 0.330
0.70 0.560 0.270 0.560
1.00 1.000 0.975 0.900
```

---

## Time sequences

### Seamless transitions between snapshots

Two things cause jarring transitions in a time sequence: brightness flicker (different auto-levels per snapshot) and positional jumps (particles teleporting between outputs). Both are solved independently.

**Fixing brightness flicker — global colour scale**

Run a quick pass over all snapshots to find the global density range, then render with fixed levels:

```python
import subprocess, re

snapshots = [f"snapshot_{i:03d}" for i in range(100, 130)]
vmins, vmaxs = [], []

for snap in snapshots:
    result = subprocess.run([
        "./imbas_renderer", "-input", snap, "-output", "/tmp/probe",
        "-isHDF5", "-xc", "56.18", "-yc", "43.35", "-zc", "49.13",
        "-lbox", "0.5", "-dark_matter", "-itmax", "1"
    ], capture_output=True, text=True)
    for line in result.stdout.splitlines():
        m = re.search(r"vmin=([\d.]+)\s+vmax=([\d.]+)", line)
        if m:
            vmins.append(float(m.group(1)))
            vmaxs.append(float(m.group(2)))

# Use a robust global range
global_vmin = sorted(vmins)[len(vmins) // 20]    # 5th percentile
global_vmax = sorted(vmaxs)[-len(vmaxs) // 20]   # 95th percentile

# Render full sequence with fixed scale
for i, snap in enumerate(snapshots):
    subprocess.run([
        "./imbas_renderer", "-input", snap,
        "-output", f"frame_{i:04d}",
        "-isHDF5", "-xc", "56.18", "-yc", "43.35", "-zc", "49.13",
        "-lbox", "0.5", "-dark_matter", "-colormap", "magma",
        "-no_auto_levels", "-vmin", str(global_vmin), "-vmax", str(global_vmax),
        "-itmax", "1"
    ])
```

**Fixing positional jumps — interpolating between snapshots**

Set the snapshot paths (`snap_a`, `snap_b`, `snap_prev`, `snap_next` in the YAML file, or `-snap_a` and so on on the command line) and `itmax`; frame times run from t = 0 at `snap_a` to t = 1 at `snap_b`. Particles are matched by `ParticleID`, so this needs HDF5 input. A particle with no match in `snap_b` stays at its `snap_a` position.

| Keys set | Motion |
|----------|--------|
| `snap_a`, `snap_b` | Straight lines |
| `snap_prev`, `snap_a`, `snap_b` | Catmull-Rom curves; velocity still jumps at `snap_b` |
| `snap_prev`, `snap_a`, `snap_b`, `snap_next` | Catmull-Rom curves with continuous velocity between intervals |

The curved modes assume equally spaced snapshots. Particles are reloaded for every frame, and `-sph_cache` is ignored because positions change. `tools/render_sequence.sh` chains intervals together.

**Velocity extrapolation from a single snapshot**

The `-interp_frac` flag shifts particle positions forward by `interp_frac × snap_dt × Velocities`, read from the HDF5 file with no unit conversion: choose `snap_dt` so that the product is in position units. This generates smooth sub-frame transitions without reading a second snapshot.

```bash
# Single interpolated frame: half-way between snapshot_122 and snapshot_123
./imbas_renderer -input snapshot_122 -output frame_half \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.5 \
    -dark_matter -colormap magma \
    -no_auto_levels -vmin 0.1 -vmax 3.5 \
    -interp_frac 0.5 -snap_dt 0.05 -itmax 1
```

| Flag | Description |
|------|-------------|
| `-interp_frac <f>` | Shift positions by `f × snap_dt × velocity`; f ∈ [0,1] |
| `-snap_dt <val>` | Time interval between snapshots in simulation units |

If `-snap_dt` is omitted, velocities are used as raw offsets scaled only by `interp_frac` — useful for exploring the velocity field visually.

**Generating a full interpolated sequence between two snapshots:**

```bash
N=10
for i in $(seq 0 $N); do
    FRAC=$(python3 -c "print($i / $N)")
    ./imbas_renderer -input snapshot_122 \
        -output "interp_${i}" \
        -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.5 \
        -dark_matter -colormap magma \
        -no_auto_levels -vmin 0.1 -vmax 3.5 \
        -interp_frac "$FRAC" -snap_dt 0.05 -itmax 1
done
```

**Full pipeline — combining both fixes in the notebook:**

```python
snapshots = [f"snapshot_{i:03d}" for i in range(100, 130)]
n_interp   = 10       # sub-frames between each snapshot pair
global_vmin = 0.1     # determined from the probe pass above
global_vmax = 3.5

frame = 0
for snap in snapshots:
    for i in range(n_interp):
        frac = i / n_interp
        subprocess.run([
            "./imbas_renderer", "-input", snap,
            "-output", f"movie_{frame:05d}",
            "-isHDF5", "-xc", "56.18", "-yc", "43.35", "-zc", "49.13",
            "-lbox", "0.5", "-dark_matter", "-colormap", "magma",
            "-no_auto_levels",
            "-vmin", str(global_vmin), "-vmax", str(global_vmax),
            "-interp_frac", str(frac), "-snap_dt", "0.05",
            "-itmax", "1"
        ])
        frame += 1

# Assemble with ffmpeg
subprocess.run([
    "ffmpeg", "-y", "-framerate", "24",
    "-i", "movie_%05d.0000.png",
    "-c:v", "libx264", "-pix_fmt", "yuv420p",
    "simulation.mp4"
])
```

This produces a movie with `n_snapshots × n_interp` frames. Particles move smoothly between outputs; brightness is consistent across the full sequence.

**Limitations of velocity extrapolation**

The interpolation is first-order (straight-line motion), which is accurate for small `interp_frac` values but breaks down near strong interactions or mergers where the velocity field changes rapidly within a snapshot interval. For cosmological dark matter simulations with `n_interp = 10` the result is visually seamless. Reduce `n_interp` or increase `snap_dt` if you see unphysical particle trajectories.

---

## Citation

If you use imbas in your work, please cite it using the metadata in [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button reads this file).

## Licence

imbas is released under the [MIT License](LICENSE).
