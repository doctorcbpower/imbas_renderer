#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <png.h>
#include <hdf5.h>

#ifdef ENABLE_MPI
#include <mpi.h>
#endif

#include "header.h"
#include "colormap.h"
#include "args.h"
#include "config.h"
#include "load_particles.h"
#include "compute_smoothing.h"
#include "postprocess.h"
#include "layers.h"
#include "wtime.h"

#ifndef IMAGE_DIMENSIONX
#define IMAGE_DIMENSIONX 768
#endif
#ifndef IMAGE_DIMENSIONY
#define IMAGE_DIMENSIONY 768
#endif

/* ------------------------------------------------------------------ */
/* Rodrigues rotation                                                   */
/*                                                                      */
/* Rotates the particle array (x,y,z) around `axis` through the point  */
/* (cx,cy,cz) by `frame * dangle` degrees, writing results to (rx,ry,  */
/* rz).  For frame 0 the angle is 0 so rx/ry/rz == x/y/z exactly.     */
/*                                                                      */
/* Formula: v_rot = v*cos(a) + (k x v)*sin(a) + k*(k.v)*(1-cos(a))    */
/* where k is the unit rotation axis and a is the angle in radians.    */
/* ------------------------------------------------------------------ */
static void rotate_particles(const float *x, const float *y, const float *z,
                             float *rx, float *ry, float *rz,
                             long long n,
                             double cx, double cy, double cz,
                             const float axis[3], float dangle_deg, int frame)
{
    float angle_rad = (float)frame * dangle_deg * (float)M_PI / 180.0f;
    float ca = cosf(angle_rad), sa = sinf(angle_rad);
    float kx = axis[0], ky = axis[1], kz = axis[2];

    for (long long pi = 0; pi < n; pi++) {
        float vx = x[pi] - (float)cx;
        float vy = y[pi] - (float)cy;
        float vz = z[pi] - (float)cz;
        float kdotv = kx*vx + ky*vy + kz*vz;
        float cpx = ky*vz - kz*vy;   /* cross product k x v */
        float cpy = kz*vx - kx*vz;
        float cpz = kx*vy - ky*vx;
        rx[pi] = (float)cx + vx*ca + cpx*sa + kx*kdotv*(1.0f - ca);
        ry[pi] = (float)cy + vy*ca + cpy*sa + ky*kdotv*(1.0f - ca);
        rz[pi] = (float)cz + vz*ca + cpz*sa + kz*kdotv*(1.0f - ca);
    }
}

/* ------------------------------------------------------------------ */
/* Usage                                                                */
/* ------------------------------------------------------------------ */
static void print_usage(const char *prog)
{
    fprintf(stdout,
        "Usage: %s [-config <file>] -input <file> -output <file> [options]\n"
        "\n"
        "  -config <file>          Load parameters from YAML file (CLI overrides)\n"
        "  -input  <file>          Snapshot root (no extension)\n"
        "  -output <file>          Output image root; frames written as root.NNNN.png\n"
        "  [-isHDF5]               HDF5 format (default: Gadget binary)\n"
        "  [-image_size nx,ny]     Image size in pixels\n"
        "  [-subsample N]          Keep every Nth particle, for quick previews\n"
        "  [-dry_run]              Check settings and files, report, and stop\n"
        "  [-units 0|1]            0=simulation units, 1=box-normalised coords\n"
        "  [-xc <val>]             X centre of view volume\n"
        "  [-yc <val>]             Y centre of view volume\n"
        "  [-zc <val>]             Z centre of view volume\n"
        "  [-lbox <val>]           Side length of view volume\n"
        "  [-itmax <N>]            N frames, fixed box (default 1)\n"
        "  [-zoom <N>]             N frames, box shrinks each iter\n"
        "  [-zoom_factor <f>]      Zoom factor per iter, 0<f<1 (default 0.5)\n"
        "  [-rot_dangle <deg>]     Degrees to rotate per frame\n"
        "  [-rot_axis x,y,z]       Rotation axis (default 0,0,1 = z)\n"
        "  [-ptype <N>]            Keep particle type N (repeatable)\n"
        "  [-all_types]            Keep all particle types\n"
        "  [-gas]                  Shorthand: keep type 0\n"
        "  [-dark_matter]          Shorthand: keep type 1\n"
        "  [-stars]                Shorthand: keep type 4\n"
        "\n"
        "Colour / opacity:\n"
        "  [-scene cluster|scattered|filament]  Apply a named preset\n"
        "  [-colormap <name>]      viridis magma inferno plasma hot fire\n"
        "                          ice grayscale coolwarm custom\n"
        "  [-reverse_colormap]     Reverse the palette\n"
        "  [-opacity <val>]        Global opacity [0,1] (default 1)\n"
        "  [-opacity_func <name>]  flat linear sqrt power log threshold\n"
        "  [-opacity_gamma <val>]  Exponent for 'power' function\n"
        "  [-opacity_threshold <v>] Cutoff for 'threshold' function\n"
        "  [-vmin <val>]           Lower density clip (log10 units)\n"
        "  [-vmax <val>]           Upper density clip (log10 units)\n"
        "  [-linear_scale]         Use linear (not log10) density\n"
        "  [-colormap_file <path>] Load custom palette from file\n"
        "  [-bg_color R,G,B[,A]]  Background colour in [0,1]\n"
        "\n"
        "Density scaling (auto-levels on by default):\n"
        "  [-no_auto_levels]       Use fixed vmin/vmax\n"
        "  [-lock_levels]          Auto-level on frame 0, lock for all frames\n"
        "  [-auto_pct_lo <val>]    Low  clip percentile 0-1 (default 0.10)\n"
        "  [-auto_pct_hi <val>]    High clip percentile 0-1 (default 1.0)\n"
        "\n"
        "Time interpolation:\n"
        "  [-interp_frac <f>]      Shift positions by f*snap_dt*velocity\n"
        "  [-snap_dt <val>]        Snapshot interval in simulation time units\n"
        "\n"
        "Kernel smoothing (requires -DKERNEL_SMOOTHING):\n"
        "  [-num_ngb <N>]          Neighbours for h estimate (default 32)\n"
        "  [-sph_eta <val>]        h = eta*dist_Nth_ngb (default 1.2)\n"
        "  [-sph_cache <file>]     Cache smoothing lengths to file\n"
        "  [-fast_smooth]          O(N) grid h estimator vs exact KNN\n"
        "\n"
        "Layers mode (physical grids for tools/colour_layers.py):\n"
        "  [-layers <out.hdf5>]    Write mass and temperature/dispersion grids\n"
        "  [-image_size nx,ny]     Default 1920,1080 in this mode; -lbox is the width\n"
        "  [-depth <val>]          Line-of-sight depth (default lbox)\n"
        "  [-spin <deg>] [-tilt <deg>]  View rotation about y, then x\n"
        "  [-layer_ngb <N>]        Neighbours (default 32 stars, 64 others)\n"
        "  [-gas_support <F>]      Arepo gas kernel radius in cell radii (default 2.5)\n"
        "  [-camera <file>]        Lines of: frame spin tilt width [lo hi]\n"
        "  [-frames first,last]    Render only these camera frames\n"
        "  [-sphere <radius>]      Spherical cut instead of the depth slab\n"
        "\n"
        "3-D grid:\n"
        "  [-ngrid_z <N>]          Depth of 3-D density grid (default min(width,256))\n",
        prog);
    fflush(stdout);
}

/* ------------------------------------------------------------------ */
/* One frame's particle data                                            */
/* ------------------------------------------------------------------ */
typedef struct {
    float *x, *y, *z;           /* selected particle positions           */
    int   *ptype;
    float *rx, *ry, *rz;        /* working copies for per-frame rotation */
    float *smoothing_length;    /* NULL in CIC mode                      */
    long long n;                /* particles held by this task           */
} frame_t;

static void frame_free(frame_t *f)
{
    free(f->x);  free(f->y);  free(f->z);  free(f->ptype);
    if (f->rx != f->x) { free(f->rx); free(f->ry); free(f->rz); }
    free(f->smoothing_length);
    memset(f, 0, sizeof(*f));
}

/* Keep every Nth particle */
static void subsample_particles(frame_t *f, int step)
{
    long long m = 0;
    for (long long i = 0; i < f->n; i += step, m++) {
        f->x[m] = f->x[i];
        f->y[m] = f->y[i];
        f->z[m] = f->z[i];
        f->ptype[m] = f->ptype[i];
    }
    f->n = m;
}

/*
 * Load (or interpolate) the particles, cut out the view volume, distribute
 * across MPI tasks and compute smoothing lengths.  Everything in `f` is built
 * afresh, so the arrays always match each other.  Returns 0 on success.
 */
static int frame_load(frame_t *f, const cli_args_t *cfg,
                      const struct sim_info *header, const char *filename)
{
    long long n_read = 0;
    int status;

    if (hermite3_mode(cfg))
        status = load_particles_hermite3(cfg, header, &f->x, &f->y, &f->z,
                                         &f->ptype, &n_read);
    else if (hermite_mode(cfg))
        status = load_particles_hermite(cfg, header, &f->x, &f->y, &f->z,
                                        &f->ptype, &n_read);
    else
        status = load_particles(cfg, header, filename, &f->x, &f->y, &f->z,
                                &f->ptype, &n_read);
    if (status != 0) return -1;

    if (cfg->isHDF5 && !hermite_mode(cfg) && !hermite3_mode(cfg)) {
        f->n = n_read;          /* selected and subsampled while reading */
    } else {
        select_particles(f->x, f->y, f->z, f->ptype, header->BoxSize, n_read,
                         cfg->xcen, cfg->ycen, cfg->zcen, cfg->lbox,
                         cfg->ptype_mask, &f->n);
        if (cfg->subsample > 1) subsample_particles(f, cfg->subsample);
    }

    /* CIC deposits add up in any order, so each task keeps the particles it
     * read and the images are summed.  Only kernel smoothing needs spatial
     * neighbours on the same task. */
#if defined(ENABLE_MPI) && defined(KERNEL_SMOOTHING)
    split_across_tasks_as_slabs(&f->x, &f->y, &f->z, &f->n,
                                cfg->xcen, cfg->ycen, cfg->zcen,
                                (float)cfg->lbox, (float)header->BoxSize);
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    if (cfg->rot_dangle == 0.0f) {
        f->rx = f->x;  f->ry = f->y;  f->rz = f->z;   /* no copy needed */
    } else {
        size_t bytes = (size_t)(f->n > 0 ? f->n : 1) * sizeof(float);
        f->rx = (float *)malloc(bytes);
        f->ry = (float *)malloc(bytes);
        f->rz = (float *)malloc(bytes);
        if (!f->rx || !f->ry || !f->rz) {
            fprintf(stderr, "malloc failed for rotation buffers\n");
            return -1;
        }
    }

    if (f->n > 0) {
        /* The cache records only the particle count and kernel settings, so
         * it cannot be trusted once positions depend on the time. */
        cli_args_t smooth_cfg = *cfg;
        if (hermite_mode(cfg) || hermite3_mode(cfg) || cfg->interp_frac != 0.0f ||
            cfg->subsample > 1)
            smooth_cfg.sph_cache[0] = '\0';

        f->smoothing_length =
            compute_smoothing_lengths(&smooth_cfg, f->x, f->y, f->z, f->n,
                                      cfg->xcen, cfg->ycen, cfg->zcen);
    }
    return 0;
}

/* Record the settings next to the output, as <root>.params.yml */
static void save_params(const cli_args_t *cfg)
{
    const char *root = cfg->layers_file[0] ? cfg->layers_file
                                           : cfg->image_file_root;
    char path[600];
    snprintf(path, sizeof(path), "%s.params.yml", root);
    FILE *fp = fopen(path, "w");
    if (!fp) {
        fprintf(stderr, "Warning: cannot write '%s'\n", path);
        return;
    }
    fputs("# Settings used by imbas_renderer; rerun with -config\n", fp);
    write_args_yaml(fp, cfg);
    fclose(fp);
}

static void stop(int status)
{
#ifdef ENABLE_MPI
    MPI_Finalize();
#endif
    exit(status);
}

/* ------------------------------------------------------------------ */
/* main                                                                 */
/* ------------------------------------------------------------------ */
int main(int argc, char *argv[])
{
    /* ---- Configuration: defaults → YAML → CLI ---- */
    cli_args_t cfg;
    cli_args_default(&cfg);

#ifdef ENABLE_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &ThisTask);
    MPI_Comm_size(MPI_COMM_WORLD, &NTask);
#else
    ThisTask = 0;
    NTask    = 1;
#endif

    if (argc < 2) {
        if (ThisTask == 0) print_usage(argv[0]);
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return 0;
    }

    /* Check to see if there is a configuration file being passed in... */
    for (int k = 1; k < argc - 1; k++) {
        if (strcmp(argv[k], "-config") == 0) {
            snprintf(cfg.config_path, sizeof(cfg.config_path),
                     "%s", argv[k + 1]);
            break;
        }
    }
    /* If yes, load in the parameters: YAML baseline, then CLI wins.
     * Any problem stops the run before particles are read. */
    int bad = 0;
    if (cfg.config_path[0] && load_yaml_config(cfg.config_path, &cfg) != 0)
        bad = 1;
    if (parse_args(argc, argv, &cfg) != 0) bad = 1;
    if (bad || validate_args(&cfg) != 0) stop(1);

    if (ThisTask == 0 && cfg.dry_run) {
        printf("Settings:\n");
        write_args_yaml(stdout, &cfg);
    }
    if (ThisTask == 0 && !cfg.dry_run) save_params(&cfg);

    /* Layers mode writes physical grids and exits */
    if (cfg.layers_file[0]) {
        if (cfg.dry_run) {
            printf("Dry run: settings and input files are OK.\n");
            stop(0);
        }
        int status = render_layers(&cfg);
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return status;
    }

    int width  = cfg.image_nx > 0 ? cfg.image_nx : IMAGE_DIMENSIONX;
    int height = cfg.image_ny > 0 ? cfg.image_ny : IMAGE_DIMENSIONY;
    cfg.image_nx = width;
    cfg.image_ny = height;

    /* Load snapshot header */
    struct sim_info header;
    memset(&header, 0, sizeof(header));
    long long NumPart      = 0;
    char      filename[256] = "";
    int       isDistributed = 0;

    if (load_snapshot_header(&cfg, &header, &NumPart,
                             filename, &isDistributed) != 0) {
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return 1;
    }

    if (cfg.dry_run) {
        if (ThisTask == 0) {
            long long total = 0, wanted = 0;
            for (int t = 0; t < header.num_types; t++) {
                total += header.nall[t];
                if (cfg.ptype_mask == -1 || (cfg.ptype_mask & (1 << t)))
                    wanted += header.nall[t];
            }
            /* assumes particles spread evenly through the box */
            double frac = cfg.lbox / header.BoxSize;
            frac = frac < 1.0 ? frac * frac * frac : 1.0;
            int whole = hermite_mode(&cfg) || hermite3_mode(&cfg) || !cfg.isHDF5;
            double kept = whole ? (double)total
                                : (double)wanted * frac / cfg.subsample;
            double bytes = cfg.rot_dangle != 0.0f ? 28.0 : 16.0;
            printf("Image: %d x %d pixels\n", width, height);
            printf("Particles in snapshot: %lld (requested types: %lld)\n",
                   total, wanted);
            printf("Particle memory: roughly %.3g GB per task (%d task(s)), "
                   "more while reading%s\n", kept * bytes / NTask / 1e9, NTask,
                   whole ? "; this mode reads whole snapshots" : "");
            printf("Dry run: settings and input files are OK.\n");
        }
        stop(0);
    }

    /* Derive simulation-unit centre */
    double xc = cfg.xcen, yc = cfg.ycen, zc = cfg.zcen;

    /* ---- Allocate image buffers ---- */
    float *data        = (float *)calloc(width * height,
                                         sizeof(float));
    float *global_data = (float *)calloc(width * height,
                                         sizeof(float));
    if (!data || !global_data) {
        fprintf(stderr, "malloc failed for image buffers\n");
        return 1;
    }

    /* ---- Render loop ---- */
    /*
     * Modes:
     *   -itmax N              N frames, fixed box
     *   -zoom  N              N frames, box shrinks by zoom_factor each iter
     *   -rot_dangle D         rotate D degrees per frame around rot_axis
     *
     * With interpolation snapshots and -itmax N > 1 the time parameter runs
     * from t=0 at the first frame to t=1 at the last, and the particles are
     * reloaded for every frame.  Otherwise they are loaded once, at
     * cfg.interp_frac.
     */
    float BoundingBox = (float)cfg.lbox;
    int   n_frames    = (cfg.zoom > 0) ? cfg.zoom : cfg.itmax;
    int   time_sweep  = (hermite_mode(&cfg) || hermite3_mode(&cfg))
                        && cfg.itmax > 1;
    char  image_file[256] = "";
    double tstart, tfinish;
    frame_t frame;
    memset(&frame, 0, sizeof(frame));

    for (int iter = 0; iter < n_frames; iter++) {
        memset(data,        0, width * height * sizeof(float));
        memset(global_data, 0, width * height * sizeof(float));

        if (iter == 0 || time_sweep) {
            if (time_sweep)
                cfg.interp_frac = (n_frames > 1)
                                ? (float)iter / (float)(n_frames - 1)
                                : 0.0f;
            frame_free(&frame);
            if (frame_load(&frame, &cfg, &header, filename) != 0) {
                fprintf(stderr, "Particle load failed at frame %d\n", iter);
#ifdef ENABLE_MPI
                MPI_Abort(MPI_COMM_WORLD, 1);
#endif
                return 1;
            }
            if (frame.n == 0 && !time_sweep && NTask == 1) {
                fprintf(stdout, "Error: no particles selected (mask=0x%x)\n",
                        (unsigned)cfg.ptype_mask);
                return 1;
            }
            if (ThisTask == 0) {
                fprintf(stdout, "Plotting %lld particles (type mask 0x%x)...\n",
                        frame.n, (unsigned)cfg.ptype_mask);
                fflush(stdout);
            }
        }

        if (frame.rx != frame.x)
        rotate_particles(frame.x, frame.y, frame.z,
                         frame.rx, frame.ry, frame.rz, frame.n,
                         xc, yc, zc, cfg.rot_axis, cfg.rot_dangle, iter);

        /* ngrid_z: cap at 256 to avoid enormous allocations at high res */
        int effective_ngrid_z = cfg.ngrid_z > 0
                              ? cfg.ngrid_z
                              : (width < 256 ? width : 256);

        tstart = wtime();
        smooth_to_mesh(frame.n, frame.smoothing_length,
                       frame.rx, frame.ry, frame.rz,
                       xc, yc, zc, BoundingBox,
                       (float)effective_ngrid_z,
                       width, height, data);
        tfinish = wtime();
        fprintf(stdout, "smooth_to_mesh - time: %.2f s\n",
                tfinish - tstart);
        fflush(stdout);

#ifdef ENABLE_MPI
        MPI_Reduce(data, global_data,
                   width * height,
                   MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);
#else
        memcpy(global_data, data,
               width * height * sizeof(float));
#endif

        if (ThisTask == 0) {
            int npix_g = width * height;

            /* Optionally fix the colour levels from the first frame */
            if (cfg.rcfg.auto_levels && cfg.lock_levels && iter == 0) {
                auto_levels_from_data(&cfg.rcfg, global_data, npix_g);
                fprintf(stdout,
                        "Levels locked: vmin=%.3f vmax=%.3f\n",
                        cfg.rcfg.vmin, cfg.rcfg.vmax);
                fflush(stdout);
                cfg.rcfg.auto_levels = 0;   /* freeze for subsequent frames */
            }

            /* After locking levels, compute absolute noise floor in
             * linear density units.
             * vmin is log10 density, so the linear noise floor is
             * 10^vmin * NOISE_FLOOR_FRACTION. Using vmin directly means
             * the threshold tracks the locked colour scale exactly.
             */
            float noise_floor_abs = powf(10.0f, cfg.rcfg.vmin) * NOISE_FLOOR_FRACTION;

            postprocess_frame(global_data, width, height, noise_floor_abs);

            snprintf(image_file, sizeof(image_file),
                     "%s.%04d.png", cfg.image_file_root, iter);
            if (write_to_png_ex(image_file,
                            width, height,
                            global_data, &cfg.rcfg) != 0) {
#ifdef ENABLE_MPI
                MPI_Abort(MPI_COMM_WORLD, 1);
#endif
                return 1;
            }
        }

        if (cfg.zoom > 0) BoundingBox *= cfg.zoom_factor;
    }

    /* Free up memory */
    frame_free(&frame);
    free(data); free(global_data);
    sim_info_free(&header);

    fprintf(stdout, "Finished.\n");
    fflush(stdout);

#ifdef ENABLE_MPI
    MPI_Finalize();
#endif
    return 0;
}
