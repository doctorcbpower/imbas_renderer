# Running on Setonix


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

## Layers movies

`scripts/setonix/render_movie.sbatch` makes a looping movie of one point in a snapshot: the camera turns about it while zooming in and out. It runs in two steps, so that colours are chosen before the long render. Build first, and set `VENV` to a Python environment with numpy, h5py and matplotlib. The commands below are run from the repository root.

**1. Render the key frames.** This writes three grid files (widest, intermediate and closest views) from one read of the snapshot:

```bash
MODE=keyframes SNAP=/path/to/snap_0125 XC=37.0 YC=37.0 ZC=37.0 VENV=$MYSOFTWARE/venv sbatch --account=<project> --export=ALL scripts/setonix/render_movie.sbatch
```

**2. Tune the colours.** Copy the `key.*.hdf5` files to your own machine and open [tools/tune_colours.ipynb](../tools/tune_colours.ipynb) in Jupyter (it also needs ipywidgets). Set `GRIDS` to where the files are. Sliders set the density limits, the hue limits and the brightness exponent; the last cell saves full-size PNGs and prints the settings for the next step.

**3. Render the movie** with those settings and the same view:

```bash
MODE=movie DENSITY_RANGE="6.6 8.5" Q_RANGE="1.2 2.3" GAMMA=1.1 SNAP=/path/to/snap_0125 XC=37.0 YC=37.0 ZC=37.0 VENV=$MYSOFTWARE/venv sbatch --account=<project> --export=ALL scripts/setonix/render_movie.sbatch
```

The output directory (under `$MYSCRATCH/imbas/`, or `OUT`) receives the camera file, one directory of PNG frames per style and, if ffmpeg is available, the movies. Submit again with the same `OUT` to resume an interrupted job.

| Variable | Default | Meaning |
|----------|---------|---------|
| `XC`, `YC`, `ZC` | required | Point the camera turns about, in snapshot units |
| `WIDTH`, `WIDTH_MIN` | 10, 3 | Widest and closest image widths, in snapshot units (comoving Mpc for SWIFT) |
| `FRAMES` | 600 | Number of frames (30 per second) |
| `TURNS`, `TILT` | 1, 20 | Rotations over the movie, and tilt amplitude in degrees |
| `SIZE`, `SUPERSAMPLE` | `1920,1080`, 2 | Movie size, and how much finer the grids are |
| `NGB` | 32 | Smoothing neighbours; fewer is sharper and noisier |
| `TYPES`, `LAYER` | `-dark_matter`, `dm` | Particle types to load, and the layer to colour |
| `STYLES` | `density composite` | Which movies to make |
| `CHUNK` | 150 | Frames per renderer run; each run reads the snapshot again |

The camera sees a sphere enclosing the widest view, so memory rises steeply with `WIDTH`; a full-box rotation is not practical for 2048³. The camera path comes from `tools/make_camera.py`; for other motions write your own file and use `render_flight.sbatch`.

[Back to the main README](../README.md)
