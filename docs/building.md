# Building

Choose your machine with `SYSTEM`, then build (the binary is `imbas_renderer`):

```bash
make clean && make
# or override on the command line without editing anything
make clean && make SYSTEM=Setonix
```

## Machine files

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

To build and run on Setonix, see [Running on Setonix](setonix.md).

## Compile-time options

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

## Compiler flags

`-O3 -ffast-math` is already in the Makefile's `CFLAGS`. It gives a 20–40% speedup on the deposit inner loops by enabling vectorisation and floating-point reassociation, at the price of small floating-point differences, which are far below anything visible in an image.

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

[Back to the main README](../README.md)
