# Performance notes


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

## Layers mode timings

Measured on an 8-core Mac with 16 GB of memory, including reading the snapshot:

| Render | Particles used | Time |
|--------|----------------|------|
| Arepo halo, 3840×2160, 32 neighbours | 0.9 million | 1.6 s |
| Same, next frame of a camera path | — | about 0.4 s |
| SWIFT full-box slab, 4096×4096 | 32 million (with periodic images) | about 40 s, 2.1 GB peak |

## CIC strip memory usage

| Resolution | Depth | Strip height | Peak RAM per strip |
|-----------|-------|-------------|-------------------|
| 768×768 | 128 | 64 | 25 MB |
| 2048×2048 | 128 | 64 | 67 MB |
| 4096×4096 | 128 | 64 | 134 MB |
| 8192×8192 | 128 | 64 | 268 MB |
| 8192×8192 | 256 | 64 | 536 MB |

Use `-DCIC_STRIP_HEIGHT=128` for fewer passes at the cost of 2× more RAM per strip. Use `-DCIC_STRIP_HEIGHT=0` to disable tiling and restore the original monolithic allocation (only practical for small images).

## Smoothing length tuning (`-fast_smooth`)

The O(N) estimator deposits particles onto a 128³ density grid using CIC, applies a single box-smooth pass, then estimates `h` from the local density via trilinear interpolation. Particles whose local density falls below `MIN_RHO_FRAC` (default 0.1) times the volume mean are skipped, which suppresses isolated-dot and grid-boundary artefacts in void regions. Pixels that no kernel covers are left empty.

To adjust the density threshold:
- `-DMIN_RHO_FRAC=0.05` — keep more sparse particles (more structure visible in voids)
- `-DMIN_RHO_FRAC=0.2` — skip more sparse particles (cleaner, emptier background)

The smoothing length cap is expressed in physical units relative to a 768px reference width, keeping it consistent regardless of output resolution. At `lbox=1`, `MAX_H_VOXELS=8` gives `h_max = 8/768 ≈ 1% of lbox` whether rendering at 768px or 8192px.

[Back to the main README](../README.md)
