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

[Back to the main README](../README.md)
