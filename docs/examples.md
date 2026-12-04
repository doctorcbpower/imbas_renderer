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

Compile with the desired resolution. Put the options in a file of their own, here `Config4k.mk`:

```makefile
OPT += -DCIC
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
    -dark_matter -colormap magma \
    -auto_pct_lo 0.1 -auto_pct_hi 0.9999 -bg_color 0,0,0,1 \
    -itmax 1
```

The CIC grid is the size of the image: 64 MB at 4096×4096 and 256 MB at 8192×8192, on top of the particles.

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
