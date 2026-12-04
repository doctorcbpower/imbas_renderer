# Examples


## Single cluster image

```bash
./imbas_renderer \
    -input snapshot_122 -output cluster \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.2 \
    -dark_matter -scene cluster \
    -fast_smooth -sph_cache snap122.hcache -itmax 1
```

## Large volume render

```bash
./imbas_renderer \
    -input snapshot_122 -output volume \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 1.0 \
    -dark_matter -colormap plasma \
    -auto_pct_lo 0.1 -auto_pct_hi 0.9999 -bg_color 0,0,0,1 \
    -fast_smooth -sph_cache snap122.hcache -itmax 1
```

## 4K or 8K movie frame (CIC mode)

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

## 36-frame rotation animation

```bash
./imbas_renderer \
    -input snapshot_122 -output frames \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 0.2 \
    -dark_matter -scene cluster \
    -fast_smooth -sph_cache snap122.hcache \
    -itmax 36 -rot_dangle 10 -rot_axis 0,1,0 -lock_levels

ffmpeg -framerate 24 -i frames.%04d.png -c:v libx264 -pix_fmt yuv420p rotation.mp4
```

## Zoom sequence

```bash
./imbas_renderer \
    -input snapshot_122 -output zoom \
    -isHDF5 -xc 56.18 -yc 43.35 -zc 49.13 -lbox 2.0 \
    -dark_matter -scene cluster \
    -fast_smooth -sph_cache snap122.hcache \
    -zoom 20 -zoom_factor 0.85 -lock_levels
```

[Back to the main README](../README.md)
