# Layers mode (physical quantities)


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

## Camera paths and movies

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

To tune colours interactively, use [tools/tune_colours.ipynb](../tools/tune_colours.ipynb). For movies on Setonix see [Running on Setonix](setonix.md#layers-movies).

[Back to the main README](../README.md)
