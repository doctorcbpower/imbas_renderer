![Imbas Banner](imbas_banner.jpg)

Imbas (n.) /'imbəs/ — Old Irish for "inspiration" - is a rendering engine for transforming raw astrophysical simulation data into high-fidelity visual maps. It reads particle snapshots in Gadget binary or HDF5 format (e.g. GADGET4, SWIFT, Arepo) and produces PNG images with full control over colourmap, opacity, density scaling, and SPH kernel smoothing. It supports single-frame renders, zoom sequences, and rotation animations, as well as interpolations between frames. It is parallelised with OpenMP and optionally MPI.

<table>
<tr>
<td width="50%"><a href="images/cosmic_web_2048.jpg"><img src="images/cosmic_web_2048.jpg" alt="Projected dark matter density in a 50 Mpc/h box" width="100%"></a></td>
<td width="50%"><a href="images/halo_layers_composite.jpg"><img src="images/halo_layers_composite.jpg" alt="Dark matter halo rendered with layers mode" width="100%"></a></td>
</tr>
<tr>
<td valign="top"><sub>Dark matter in a 50 Mpc/h cosmological box simulated with SWIFT using 2048³ particles, coloured by projected density. Click to enlarge.</sub></td>
<td valign="top"><sub>Dark matter in a halo from a cosmological zoom simulation at z = 0, rendered with <a href="docs/layers.md">layers mode</a>. Brightness shows projected surface density and hue the local velocity dispersion, from blue (low) to red (high); the densest centre tends to white. Click to enlarge.</sub></td>
</tr>
</table>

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

## Quick start

On macOS with Homebrew (for other systems see [Building](docs/building.md)):

```bash
brew install gcc hdf5 libpng libyaml
make
```

Render dark matter from an HDF5 snapshot (give `-input` without `.hdf5`):

```bash
./imbas_renderer \
    -input snapshot_122 -output cluster \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.2 \
    -dark_matter -scene cluster -itmax 1
```

## Documentation

| Page | Contents |
|------|----------|
| [Building](docs/building.md) | Dependencies, machine files, compile-time options |
| [Usage](docs/usage.md) | Configuration files, command-line flags, custom colourmaps |
| [Examples](docs/examples.md) | Single images, large frames, rotations and zooms |
| [Layers mode](docs/layers.md) | Physical-quantity grids, colouring and camera-path movies |
| [Time sequences](docs/time-sequences.md) | Interpolating between snapshots |
| [Running on Setonix](docs/setonix.md) | Build script and Slurm jobs |
| [Performance](docs/performance.md) | Timings, memory use and smoothing-length tuning |
| [Source files and tools](docs/source.md) | What each file does |

## Citation

If you use imbas in your work, please cite it using the metadata in [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button reads this file).

## Licence

imbas is released under the [MIT License](LICENSE).
