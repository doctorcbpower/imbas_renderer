# Time sequences


## Seamless transitions between snapshots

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

[Back to the main README](../README.md)
