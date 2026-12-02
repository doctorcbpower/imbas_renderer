/*
 * layers.c — project physical quantities onto 2-D grids.
 *
 * One layer per selected particle type.  Each holds
 *
 *   mass     sum of particle mass per unit area          (code units)
 *   mass_q   sum of particle mass * q per unit area
 *
 * so that mass_q / mass is the mass-weighted mean of q along the line of
 * sight.  q is log10(temperature / K) for gas and log10(local 3-D velocity
 * dispersion / km s^-1) for collisionless particles.  Colour mapping is done
 * separately (tools/colour_layers.py), so it can be tuned without rendering
 * again.
 *
 * Kernel support radius, following the conventions of the temet toolkit
 * (D. Nelson, github.com/dnelson/temet):
 *
 *   gas     2.5 * cell radius (3 m / 4 pi rho)^(1/3)  if Density is present,
 *           else 1.825742 * SmoothingLength (SWIFT cubic spline),
 *           else distance to the 32nd neighbour
 *   stars   distance to the 32nd neighbour
 *   others  distance to the 64th neighbour
 *
 * Every particle's pixel weights sum to its mass.  Nothing is skipped for
 * being diffuse.
 *
 * With a camera file many views are rendered from one load: particles and
 * smoothing lengths are prepared once, then each view is rotated, projected
 * and written to its own file.
 *
 * Velocities follow the Gadget/Arepo convention (peculiar = stored * sqrt(a)).
 * Single task only; shared-memory parallel with OpenMP.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#include <hdf5.h>

#ifdef ENABLE_OPENMP
#include <omp.h>
#endif

#include "layers.h"
#include "globals.h"
#include "kernels.h"
#include "flat_kd_tree.h"

#define MAX_TYPES        32
#define GAS_CELL_FACTOR  2.5      /* support radius / cell radius          */
#define SWIFT_SUPPORT    1.825742 /* support radius / SmoothingLength      */
#define NGB_STARS        32
#define NGB_OTHER        64
#define H_MIN_PX         0.25f    /* support radius of half a pixel        */
#define H_LEVEL_PX       8.0f     /* wider kernels go to a coarser grid    */
#define MAX_LEVEL        8        /* coarsest grid: 2^8 pixels per cell    */
#define LOAD_MARGIN      1.2      /* extra radius so edge neighbours exist */

#define PROTON_MASS_G    1.67262192e-24
#define BOLTZMANN_CGS    1.380649e-16
#define HYDROGEN_X       0.76

/* ------------------------------------------------------------------ */
/* Snapshot description                                                */
/* ------------------------------------------------------------------ */
typedef struct {
    int    num_files;
    double box;                    /* 0 if unknown (non-periodic)        */
    double mass_table[MAX_TYPES];
    double time, hubble;
    double unit_length, unit_mass, unit_velocity;   /* cgs; 0 if unknown */
} snap_info_t;

/* Particles of one type near the view, positions relative to the centre */
typedef struct {
    long long n, capacity;
    float *pos;                    /* 3n */
    float *vel;                    /* 3n, or NULL                        */
    float *mass;
    float *radius;                 /* gas: support radius from the file  */
    float *q;                      /* quantity for the colour channel    */
    int    have_vel, have_radius, have_q;
} parts_t;

static void parts_free(parts_t *p)
{
    free(p->pos); free(p->vel); free(p->mass); free(p->radius); free(p->q);
    memset(p, 0, sizeof(*p));
}

static int parts_reserve(parts_t *p, long long need)
{
    if (need <= p->capacity) return 0;
    long long cap = p->capacity ? p->capacity : 65536;
    while (cap < need) cap *= 2;

#define GROW(field, per) do {                                            \
        float *tmp = (float *)realloc(p->field, sizeof(float) * (per) * cap); \
        if (!tmp) return -1;                                             \
        p->field = tmp;                                                  \
    } while (0)
    GROW(pos, 3); GROW(vel, 3); GROW(mass, 1); GROW(radius, 1); GROW(q, 1);
#undef GROW
    p->capacity = cap;
    return 0;
}

/* ------------------------------------------------------------------ */
/* HDF5 helpers                                                        */
/* ------------------------------------------------------------------ */

/* Read up to nmax values of attribute `name` from /Header or /Parameters.
 * Returns the number of values read, 0 if absent. */
static int read_attr(hid_t file, const char *name, double *out, int nmax)
{
    static const char *groups[] = {"/Header", "/Parameters"};
    for (int g = 0; g < 2; g++) {
        if (H5Lexists(file, groups[g], H5P_DEFAULT) <= 0) continue;
        if (H5Aexists_by_name(file, groups[g], name, H5P_DEFAULT) <= 0) continue;
        hid_t a = H5Aopen_by_name(file, groups[g], name, H5P_DEFAULT, H5P_DEFAULT);
        hid_t s = H5Aget_space(a);
        long long n = H5Sget_simple_extent_npoints(s);
        double *buf = (double *)malloc(sizeof(double) * (n > 0 ? n : 1));
        int got = 0;
        if (buf && n > 0 && H5Aread(a, H5T_NATIVE_DOUBLE, buf) >= 0) {
            got = (n < nmax) ? (int)n : nmax;
            memcpy(out, buf, sizeof(double) * got);
        }
        free(buf);
        H5Sclose(s);
        H5Aclose(a);
        if (got) return got;
    }
    return 0;
}

/*
 * Read a whole dataset of ncomp values per particle as floats.  Returns a new
 * buffer, or NULL if the dataset is absent or has the wrong size.
 */
static float *read_floats(hid_t group, const char *name,
                          long long npart, int ncomp)
{
    if (H5Lexists(group, name, H5P_DEFAULT) <= 0) return NULL;
    hid_t d = H5Dopen2(group, name, H5P_DEFAULT);
    hid_t s = H5Dget_space(d);
    float *buf = NULL;
    if (H5Sget_simple_extent_npoints(s) == npart * ncomp) {
        buf = (float *)malloc(sizeof(float) * npart * ncomp);
        if (buf && H5Dread(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL,
                           H5P_DEFAULT, buf) < 0) {
            free(buf);
            buf = NULL;
        }
    }
    H5Sclose(s);
    H5Dclose(d);
    return buf;
}

static void snapshot_path(char *out, size_t len, const char *root,
                          int file, int num_files)
{
    if (num_files > 1)
        snprintf(out, len, "%s.%d.hdf5", root, file);
    else
        snprintf(out, len, "%s.hdf5", root);
}

static int read_snap_info(const char *root, snap_info_t *info)
{
    char path[1024];
    memset(info, 0, sizeof(*info));

    snprintf(path, sizeof(path), "%s.hdf5", root);
    FILE *fp = fopen(path, "r");
    if (fp) fclose(fp);
    else snprintf(path, sizeof(path), "%s.0.hdf5", root);

    hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) {
        fprintf(stderr, "layers: cannot open '%s'\n", path);
        return -1;
    }
    double v;
    info->num_files = read_attr(f, "NumFilesPerSnapshot", &v, 1) ? (int)v : 1;
    if (read_attr(f, "BoxSize", &v, 1)) info->box = v;
    read_attr(f, "MassTable", info->mass_table, MAX_TYPES);
    info->time = read_attr(f, "Time", &v, 1) ? v : 1.0;
    if (read_attr(f, "HubbleParam", &v, 1))              info->hubble = v;
    if (read_attr(f, "UnitLength_in_cm", &v, 1))         info->unit_length = v;
    if (read_attr(f, "UnitMass_in_g", &v, 1))            info->unit_mass = v;
    if (read_attr(f, "UnitVelocity_in_cm_per_s", &v, 1)) info->unit_velocity = v;
    H5Fclose(f);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Load one particle type within `rload` of the centre                 */
/* ------------------------------------------------------------------ */
static int load_type(const char *root, const snap_info_t *info, int type,
                     const double centre[3], double rload, parts_t *p)
{
    double kms = info->unit_velocity > 0 ? info->unit_velocity / 1.0e5 : 1.0;
    double vscale = sqrt(info->time > 0 && info->time <= 1.0001 ? info->time : 1.0)
                  * kms;
    int first = 1;

    memset(p, 0, sizeof(*p));

    for (int file = 0; file < info->num_files; file++) {
        char path[1024], gname[32];
        snapshot_path(path, sizeof(path), root, file, info->num_files);
        hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (f < 0) {
            fprintf(stderr, "layers: cannot open '%s'\n", path);
            return -1;
        }
        snprintf(gname, sizeof(gname), "PartType%d", type);
        if (H5Lexists(f, gname, H5P_DEFAULT) <= 0) { H5Fclose(f); continue; }
        hid_t g = H5Gopen2(f, gname, H5P_DEFAULT);

        long long n = 0;
        if (H5Lexists(g, "Coordinates", H5P_DEFAULT) > 0) {
            hid_t d = H5Dopen2(g, "Coordinates", H5P_DEFAULT);
            hid_t s = H5Dget_space(d);
            n = H5Sget_simple_extent_npoints(s) / 3;
            H5Sclose(s);
            H5Dclose(d);
        }
        if (n == 0) { H5Gclose(g); H5Fclose(f); continue; }

        /* Coordinates in double: the offset from the centre keeps precision */
        double *xyz = (double *)malloc(sizeof(double) * 3 * n);
        hid_t d = H5Dopen2(g, "Coordinates", H5P_DEFAULT);
        herr_t st = xyz ? H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                                  H5P_DEFAULT, xyz) : -1;
        H5Dclose(d);

        float *vel  = read_floats(g, "Velocities", n, 3);
        float *mass = read_floats(g, "Masses", n, 1);
        float *rho = NULL, *hsml = NULL, *temp = NULL, *u = NULL, *xe = NULL;
        if (type == 0) {
            rho  = read_floats(g, "Density", n, 1);
            hsml = read_floats(g, "SmoothingLength", n, 1);
            if (!hsml) hsml = read_floats(g, "SmoothingLengths", n, 1);
            temp = read_floats(g, "Temperature", n, 1);
            if (!temp) temp = read_floats(g, "Temperatures", n, 1);
            u    = read_floats(g, "InternalEnergy", n, 1);
            if (!u) u = read_floats(g, "InternalEnergies", n, 1);
            xe   = read_floats(g, "ElectronAbundance", n, 1);
        }

        int bad = 0;
        if (st < 0) {
            fprintf(stderr, "layers: cannot read %s/Coordinates in '%s'\n",
                    gname, path);
            bad = 1;
        } else if (!mass && info->mass_table[type] <= 0.0) {
            fprintf(stderr, "layers: %s has no Masses and no MassTable entry\n",
                    gname);
            bad = 1;
        }

        int have_vel    = (vel != NULL);
        int have_radius = (type == 0) && ((rho && mass) || (rho && info->mass_table[0] > 0) || hsml);
        int have_temp   = (type == 0) &&
                          (temp || (u && info->unit_velocity > 0));
        if (first) {
            p->have_vel    = have_vel;
            p->have_radius = have_radius;
            p->have_q      = have_temp;
            first = 0;
        } else {
            p->have_vel    &= have_vel;
            p->have_radius &= have_radius;
            p->have_q      &= have_temp;
        }

        for (long long i = 0; !bad && i < n; i++) {
            double d3[3], r2 = 0.0;
            for (int k = 0; k < 3; k++) {
                d3[k] = xyz[3*i + k] - centre[k];
                if (info->box > 0) d3[k] -= info->box * floor(d3[k] / info->box + 0.5);
                r2 += d3[k] * d3[k];
            }
            if (r2 > rload * rload) continue;

            if (parts_reserve(p, p->n + 1) != 0) {
                fprintf(stderr, "layers: out of memory\n");
                bad = 1;
                break;
            }
            long long j = p->n++;
            double m = mass ? mass[i] : info->mass_table[type];
            p->mass[j] = (float)m;
            for (int k = 0; k < 3; k++) {
                p->pos[3*j + k] = (float)d3[k];
                p->vel[3*j + k] = vel ? (float)(vel[3*i + k] * vscale) : 0.0f;
            }
            p->radius[j] = 0.0f;
            if (have_radius) {
                if (rho && rho[i] > 0.0f)
                    p->radius[j] = (float)(GAS_CELL_FACTOR *
                                   cbrt(3.0 * m / (4.0 * M_PI * rho[i])));
                else if (hsml)
                    p->radius[j] = (float)(SWIFT_SUPPORT * hsml[i]);
            }
            p->q[j] = 0.0f;
            if (have_temp) {
                double T;
                if (temp) {
                    T = temp[i];
                } else {
                    double ne = xe ? xe[i] : 1.158;       /* fully ionised */
                    double mu = 4.0 / (1.0 + 3.0*HYDROGEN_X
                                       + 4.0*HYDROGEN_X*ne);
                    double ucgs = u[i] * info->unit_velocity * info->unit_velocity;
                    T = (2.0/3.0) * ucgs * mu * PROTON_MASS_G / BOLTZMANN_CGS;
                }
                p->q[j] = (float)log10(T > 1.0 ? T : 1.0);
            }
        }

        free(xyz); free(vel); free(mass);
        free(rho); free(hsml); free(temp); free(u); free(xe);
        H5Gclose(g);
        H5Fclose(f);
        if (bad) return -1;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Neighbour search: support radius and local velocity dispersion      */
/* ------------------------------------------------------------------ */
static int neighbour_pass(parts_t *p, int k, int want_radius, int want_sigma)
{
    int n = (int)p->n;
    float *tpos = (float *)malloc(sizeof(float) * 3 * n);
    int   *idx  = (int   *)malloc(sizeof(int) * n);
    if (!tpos || !idx) { free(tpos); free(idx); return -1; }
    memcpy(tpos, p->pos, sizeof(float) * 3 * n);
    for (int i = 0; i < n; i++) idx[i] = i;

    kd_tree_t *tree = kd_build_indexed(tpos, idx, n);
    int failed = 0;

#ifdef ENABLE_OPENMP
#pragma omp parallel reduction(+:failed)
#endif
    {
        float *r2   = (float *)malloc(sizeof(float) * k);
        int   *rows = (int   *)malloc(sizeof(int) * k);
        if (!r2 || !rows) failed++;

        /* Queries run in tree order, so consecutive ones share cache lines */
#ifdef ENABLE_OPENMP
#pragma omp for schedule(dynamic, 1024)
#endif
        for (int row = 0; row < n; row++) {
            if (!r2 || !rows) continue;
            int i = idx[row];
            int found = kd_knn_rows(tree, tpos + (size_t)row * 3, k, r2, rows);

            if (want_radius)
                p->radius[i] = sqrtf(r2[0]);

            if (want_sigma) {
                /* Mass-weighted, measured relative to this particle */
                double msum = 0, mean[3] = {0, 0, 0}, sq = 0;
                for (int j = 0; j < found; j++) {
                    int o = idx[rows[j]];
                    double m = p->mass[o];
                    msum += m;
                    for (int c = 0; c < 3; c++) {
                        double dv = p->vel[3*(size_t)o + c] - p->vel[3*(size_t)i + c];
                        mean[c] += m * dv;
                        sq      += m * dv * dv;
                    }
                }
                double var = sq / msum;
                for (int c = 0; c < 3; c++)
                    var -= (mean[c] / msum) * (mean[c] / msum);
                double sigma = sqrt(var > 0 ? var : 0);
                p->q[i] = (float)log10(sigma > 1e-3 ? sigma : 1e-3);
            }
        }
        free(r2); free(rows);
    }

    kd_free(tree);
    free(tpos); free(idx);
    return failed ? -1 : 0;
}

/* ------------------------------------------------------------------ */
/* Mass-conserving two-channel deposit of the projected cubic spline   */
/* ------------------------------------------------------------------ */
#define KTAB 4096
static float ktab[KTAB + 1];

static void build_kernel_table(void)
{
    tabulate_projected_kernel();
    for (int i = 0; i <= KTAB; i++)
        ktab[i] = get_projected_kernel_value(sqrtf(4.0f * i / (float)KTAB));
    ktab[KTAB] = 0.0f;
}

static inline float kernel_q2(float q2)
{
    if (q2 >= 4.0f) return 0.0f;
    float f = q2 * (KTAB * 0.25f);
    int   i = (int)f;
    return ktab[i] + (f - i) * (ktab[i+1] - ktab[i]);
}

/* px,py,h in pixels.  grid0 receives mass, grid1 mass*q. */
static void deposit(long long n, const float *px, const float *py,
                    const float *h, const float *mass, const float *q,
                    int nx, int ny, float *grid0, float *grid1)
{
    int nbands = ny < 128 ? ny : 128;

    /* Each band of rows is owned by one thread, so no locking is needed */
#ifdef ENABLE_OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int band = 0; band < nbands; band++) {
        int ylo = (int)((long long)band * ny / nbands);
        int yhi = (int)((long long)(band + 1) * ny / nbands);

        for (long long i = 0; i < n; i++) {
            float sup = 2.0f * h[i];
            float x = px[i], y = py[i];
            if (y + sup < (float)ylo || y - sup >= (float)yhi) continue;
            if (x + sup < 0.0f || x - sup >= (float)nx) continue;

            float inv  = 1.0f / h[i];
            float norm = inv * inv;

            if (h[i] < 2.0f) {
                /* Too few pixels for the sampled kernel to sum to one */
                int cx = (int)floorf(x), cy = (int)floorf(y);
                int dn = (int)ceilf(sup);
                float sum = 0.0f;
                for (int iy = cy - dn; iy <= cy + dn; iy++)
                    for (int ix = cx - dn; ix <= cx + dn; ix++) {
                        float dx = (ix + 0.5f - x) * inv, dy = (iy + 0.5f - y) * inv;
                        sum += kernel_q2(dx*dx + dy*dy);
                    }
                sum *= norm;
                if (sum > 0.0f) {
                    norm /= sum;
                } else {
                    if (cx >= 0 && cx < nx && cy >= ylo && cy < yhi) {
                        size_t at = (size_t)cy * nx + cx;
                        grid0[at] += mass[i];
                        grid1[at] += mass[i] * q[i];
                    }
                    continue;
                }
            }

            int iy0 = (int)floorf(y - sup), iy1 = (int)floorf(y + sup) + 1;
            if (iy0 < ylo) iy0 = ylo;
            if (iy1 > yhi) iy1 = yhi;

            float m0 = mass[i] * norm, m1 = mass[i] * q[i] * norm;

            for (int iy = iy0; iy < iy1; iy++) {
                float dy = iy + 0.5f - y;
                float rem = sup*sup - dy*dy;
                if (rem <= 0.0f) continue;
                float half = sqrtf(rem);
                int ix0 = (int)ceilf (x - half - 0.5f);
                int ix1 = (int)floorf(x + half - 0.5f) + 1;
                if (ix0 < 0)  ix0 = 0;
                if (ix1 > nx) ix1 = nx;
                float dy2 = dy*dy * inv*inv;
                float *r0 = grid0 + (size_t)iy * nx;
                float *r1 = grid1 + (size_t)iy * nx;
                for (int ix = ix0; ix < ix1; ix++) {
                    float dx = (ix + 0.5f - x) * inv;
                    float w  = kernel_q2(dx*dx + dy2);
                    r0[ix] += w * m0;
                    r1[ix] += w * m1;
                }
            }
        }
    }
}

/* ------------------------------------------------------------------ */
/* Multi-resolution deposit                                            */
/*                                                                      */
/* A kernel many pixels wide is smooth, so it is deposited on a grid    */
/* with 2^L pixels per cell (keeping h >= H_LEVEL_PX cells) which is    */
/* then interpolated up.  The cost per particle stays bounded however    */
/* far the view zooms in, and no kernel has to be capped.               */
/* ------------------------------------------------------------------ */
static inline int level_of(float h)
{
    int level = 0;
    while (level < MAX_LEVEL && h >= H_LEVEL_PX * (float)(2 << level)) level++;
    return level;
}

/*
 * Add a coarse grid (f pixels per cell, one padding cell on every side) to the
 * fine grid.  Bilinear interpolation at pixel centres conserves the total.
 */
static void upsample_add(const float *coarse, int cnx, int f,
                         float *fine, int nx, int ny)
{
    float per_pixel = 1.0f / ((float)f * (float)f);

#ifdef ENABLE_OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int iy = 0; iy < ny; iy++) {
        float v  = (iy + 0.5f) / f + 0.5f;
        int   ky = (int)v;
        float ty = v - ky;
        const float *r0 = coarse + (size_t)ky * cnx;
        const float *r1 = r0 + cnx;
        float *out = fine + (size_t)iy * nx;
        for (int ix = 0; ix < nx; ix++) {
            float u  = (ix + 0.5f) / f + 0.5f;
            int   kx = (int)u;
            float tx = u - kx;
            float a = r0[kx] + tx * (r0[kx+1] - r0[kx]);
            float b = r1[kx] + tx * (r1[kx+1] - r1[kx]);
            out[ix] += per_pixel * (a + ty * (b - a));
        }
    }
}

static int deposit_pyramid(long long n, const float *px, const float *py,
                           const float *h, const float *mass, const float *q,
                           int nx, int ny, float *grid0, float *grid1)
{
    long long start[MAX_LEVEL + 2] = {0};
    for (long long i = 0; i < n; i++) start[level_of(h[i]) + 1]++;
    for (int L = 0; L <= MAX_LEVEL; L++) start[L+1] += start[L];

    /* Reorder by level, converting to that level's cell units */
    size_t bytes = sizeof(float) * (n > 0 ? n : 1);
    float *lx = (float *)malloc(bytes), *ly = (float *)malloc(bytes);
    float *lh = (float *)malloc(bytes), *lm = (float *)malloc(bytes);
    float *lq = (float *)malloc(bytes);
    int status = -1;
    if (!lx || !ly || !lh || !lm || !lq) goto done;

    long long next[MAX_LEVEL + 1];
    memcpy(next, start, sizeof(next));
    for (long long i = 0; i < n; i++) {
        int L = level_of(h[i]);
        float inv = 1.0f / (float)(1 << L);
        float pad = L ? 1.0f : 0.0f;
        long long j = next[L]++;
        lx[j] = px[i] * inv + pad;
        ly[j] = py[i] * inv + pad;
        lh[j] = h[i] * inv;
        lm[j] = mass[i];
        lq[j] = q[i];
    }

    deposit(start[1], lx, ly, lh, lm, lq, nx, ny, grid0, grid1);

    for (int L = 1; L <= MAX_LEVEL; L++) {
        long long s = start[L], count = start[L+1] - s;
        if (count == 0) continue;
        int f = 1 << L;
        int cnx = (nx + f - 1) / f + 2, cny = (ny + f - 1) / f + 2;
        float *c0 = (float *)calloc((size_t)cnx * cny, sizeof(float));
        float *c1 = (float *)calloc((size_t)cnx * cny, sizeof(float));
        if (!c0 || !c1) { free(c0); free(c1); goto done; }
        deposit(count, lx + s, ly + s, lh + s, lm + s, lq + s,
                cnx, cny, c0, c1);
        upsample_add(c0, cnx, f, grid0, nx, ny);
        upsample_add(c1, cnx, f, grid1, nx, ny);
        free(c0); free(c1);
    }
    status = 0;

done:
    free(lx); free(ly); free(lh); free(lm); free(lq);
    return status;
}

/* ------------------------------------------------------------------ */
/* Output                                                              */
/* ------------------------------------------------------------------ */
static void write_attr_d(hid_t obj, const char *name, const double *v, int n)
{
    hsize_t dim = (hsize_t)n;
    hid_t s = (n == 1) ? H5Screate(H5S_SCALAR) : H5Screate_simple(1, &dim, NULL);
    hid_t a = H5Acreate2(obj, name, H5T_NATIVE_DOUBLE, s, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(a, H5T_NATIVE_DOUBLE, v);
    H5Aclose(a);
    H5Sclose(s);
}

static void write_attr_s(hid_t obj, const char *name, const char *value)
{
    hid_t t = H5Tcopy(H5T_C_S1);
    H5Tset_size(t, strlen(value) + 1);
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate2(obj, name, t, s, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(a, t, value);
    H5Aclose(a);
    H5Sclose(s);
    H5Tclose(t);
}

static int write_grid(hid_t group, const char *name, const float *data,
                      int nx, int ny)
{
    hsize_t dims[2] = {(hsize_t)ny, (hsize_t)nx};
    hid_t s = H5Screate_simple(2, dims, NULL);
    hid_t d = H5Dcreate2(group, name, H5T_NATIVE_FLOAT, s,
                         H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = H5Dwrite(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
    H5Dclose(d);
    H5Sclose(s);
    return (st < 0) ? -1 : 0;
}

/* ------------------------------------------------------------------ */
/* Camera path                                                         */
/* ------------------------------------------------------------------ */
typedef struct {
    double centre[3], width, height, depth, spin, tilt;
    double sphere;                 /* > 0: spherical cut of this radius  */
    double range[2];               /* colour limits carried to the output */
    int    has_range;
    int    frame;
    int    nx, ny;
} view_t;

/*
 * Read "frame spin tilt width [lo hi]" lines ('#' starts a comment), keeping
 * frames in [first, last] (last < 0: no upper limit).  Widths are multiplied by
 * `scale`.  Returns the number of views, or -1 on error.
 */
static int read_camera(const char *path, const view_t *base, double scale,
                       int first, int last, view_t **out, double *max_width)
{
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "layers: cannot open camera file '%s'\n", path);
        return -1;
    }
    view_t *views = NULL;
    int n = 0, cap = 0, lineno = 0;
    char line[512];
    *max_width = 0.0;

    while (fgets(line, sizeof(line), fp)) {
        lineno++;
        const char *c = line;
        while (*c == ' ' || *c == '\t') c++;
        if (*c == '#' || *c == '\n' || *c == '\r' || *c == '\0') continue;

        view_t v = *base;
        int got = sscanf(c, "%d %lf %lf %lf %lf %lf", &v.frame, &v.spin,
                         &v.tilt, &v.width, &v.range[0], &v.range[1]);
        if ((got != 4 && got != 6) || v.width <= 0 || v.frame < 0) {
            fprintf(stderr, "layers: %s line %d: expected "
                    "'frame spin tilt width [lo hi]'\n", path, lineno);
            goto fail;
        }
        v.has_range = (got == 6);
        v.width  *= scale;
        v.height  = v.width * v.ny / v.nx;

        /* The loaded volume covers the whole path, so that a subset of frames
         * looks exactly as it does in a full run */
        if (v.width > *max_width) *max_width = v.width;
        if (v.frame < first || (last >= 0 && v.frame > last)) continue;

        if (n == cap) {
            cap = cap ? 2 * cap : 256;
            view_t *tmp = (view_t *)realloc(views, sizeof(view_t) * cap);
            if (!tmp) goto fail;
            views = tmp;
        }
        views[n++] = v;
    }
    fclose(fp);
    *out = views;
    return n;

fail:
    fclose(fp);
    free(views);
    return -1;
}

/* ------------------------------------------------------------------ */
/* One layer: prepared once, projected for every view                  */
/* ------------------------------------------------------------------ */
typedef struct {
    parts_t     p;
    char        name[32];
    const char *quantity;
} layer_t;

/* Load a type and compute its smoothing radii and colour quantity */
static int prepare_layer(const cli_args_t *cfg, const snap_info_t *info,
                         const double centre[3], double rload, int type,
                         layer_t *layer)
{
    static const char *names[] = {"gas", "dm", "PartType2", "PartType3", "stars"};
    memset(layer, 0, sizeof(*layer));
    if (type < 5) snprintf(layer->name, sizeof(layer->name), "%s", names[type]);
    else          snprintf(layer->name, sizeof(layer->name), "PartType%d", type);

    parts_t *p = &layer->p;
    if (load_type(cfg->file_root, info, type, centre, rload, p) != 0) return -1;
    if (p->n == 0) {
        printf("layers: %s: no particles near the view, skipped\n", layer->name);
        return 0;
    }
    if (p->n > 2000000000LL) {
        fprintf(stderr, "layers: %s: too many particles\n", layer->name);
        return -1;
    }

    int k = cfg->layer_ngb > 0 ? cfg->layer_ngb
          : (type == 0 || type == 4) ? NGB_STARS : NGB_OTHER;
    int want_radius = !p->have_radius;
    int want_sigma  = (type != 0) && p->have_vel;

    printf("layers: %s: %lld particles; smoothing from %s\n", layer->name, p->n,
           want_radius ? "nearest neighbours" : "snapshot gas fields");
    fflush(stdout);

    if ((want_radius || want_sigma) &&
        neighbour_pass(p, k, want_radius, want_sigma) != 0) {
        fprintf(stderr, "layers: neighbour search failed\n");
        return -1;
    }
    layer->quantity = want_sigma ? "log10_sigma_kms"
                    : p->have_q  ? "log10_temperature_K" : "none";
    return 0;
}

/* Rotate (spin about y, then tilt about x), project, deposit and write */
static int project_layer(const layer_t *layer, const view_t *v, hid_t out)
{
    const parts_t *p = &layer->p;
    size_t bytes = sizeof(float) * p->n;
    float *px = (float *)malloc(bytes), *py = (float *)malloc(bytes);
    float *ph = (float *)malloc(bytes), *pm = (float *)malloc(bytes);
    float *pq = (float *)malloc(bytes);
    size_t npix = (size_t)v->nx * v->ny;
    float *g0 = (float *)calloc(npix, sizeof(float));
    float *g1 = (float *)calloc(npix, sizeof(float));
    int status = -1;
    if (!px || !py || !ph || !pm || !pq || !g0 || !g1) {
        fprintf(stderr, "layers: out of memory\n");
        goto done;
    }

    double a = v->spin * M_PI / 180.0, b = v->tilt * M_PI / 180.0;
    double ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b);
    double ppu = v->nx / v->width;               /* pixels per length unit */
    long long m = 0;
    double mass_in = 0.0;

    for (long long i = 0; i < p->n; i++) {
        double x = p->pos[3*i], y = p->pos[3*i+1], z = p->pos[3*i+2];
        if (v->sphere > 0 && x*x + y*y + z*z > v->sphere * v->sphere) continue;

        double x1 =  ca*x + sa*z;
        double z1 = -sa*x + ca*z;
        double y2 =  cb*y - sb*z1;
        double z2 =  sb*y + cb*z1;

        if (v->sphere <= 0 && fabs(z2) > 0.5 * v->depth) continue;
        double r = p->radius[i];
        if (fabs(x1) > 0.5*v->width + r || fabs(y2) > 0.5*v->height + r) continue;

        double h = 0.5 * r * ppu;                /* kernel support is 2h   */
        if (h < H_MIN_PX) h = H_MIN_PX;

        px[m] = (float)(x1 * ppu + 0.5 * v->nx);
        py[m] = (float)(y2 * ppu + 0.5 * v->ny);
        ph[m] = (float)h;
        pm[m] = p->mass[i];
        pq[m] = p->q[i];
        if (px[m] >= 0 && px[m] < v->nx && py[m] >= 0 && py[m] < v->ny)
            mass_in += p->mass[i];
        m++;
    }

    if (deposit_pyramid(m, px, py, ph, pm, pq, v->nx, v->ny, g0, g1) != 0) {
        fprintf(stderr, "layers: out of memory in deposit\n");
        goto done;
    }

    /* Per pixel -> per unit area */
    float inv_area = (float)(ppu * ppu);
    double total = 0.0;
    for (size_t j = 0; j < npix; j++) {
        total += g0[j];
        g0[j] *= inv_area;
        g1[j] *= inv_area;
    }
    printf("layers: %s: deposited %lld particles; mass in image %.6g "
           "(particles centred in image %.6g)\n",
           layer->name, m, total, mass_in);

    hid_t grp = H5Gcreate2(out, layer->name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    double count = (double)m;
    write_attr_s(grp, "quantity", layer->quantity);
    write_attr_d(grp, "particles", &count, 1);
    status = write_grid(grp, "mass", g0, v->nx, v->ny);
    if (status == 0) status = write_grid(grp, "mass_q", g1, v->nx, v->ny);
    H5Gclose(grp);

done:
    free(px); free(py); free(ph); free(pm); free(pq);
    free(g0); free(g1);
    return status;
}

/* Write one view of every layer to `path` */
static int write_view(const char *path, const snap_info_t *info,
                      const view_t *v, const layer_t *layers, int nlayers)
{
    hid_t out = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (out < 0) {
        fprintf(stderr, "layers: cannot create '%s'\n", path);
        return -1;
    }
    write_attr_d(out, "centre", v->centre, 3);
    write_attr_d(out, "width",  &v->width, 1);
    write_attr_d(out, "height", &v->height, 1);
    write_attr_d(out, "depth",  &v->depth, 1);
    write_attr_d(out, "sphere", &v->sphere, 1);
    write_attr_d(out, "spin",   &v->spin, 1);
    write_attr_d(out, "tilt",   &v->tilt, 1);
    if (v->has_range) write_attr_d(out, "density_range", v->range, 2);
    write_attr_d(out, "Time",   &info->time, 1);
    write_attr_d(out, "HubbleParam",      &info->hubble, 1);
    write_attr_d(out, "UnitLength_in_cm", &info->unit_length, 1);
    write_attr_d(out, "UnitMass_in_g",    &info->unit_mass, 1);

    int status = 0;
    for (int i = 0; i < nlayers && status == 0; i++)
        status = project_layer(&layers[i], v, out);

    H5Fclose(out);
    if (status == 0) printf("layers: wrote %s\n", path);
    fflush(stdout);
    return status;
}

/* ------------------------------------------------------------------ */
/* Entry point                                                         */
/* ------------------------------------------------------------------ */
int render_layers(const cli_args_t *cfg)
{
    if (!cfg->isHDF5) {
        fprintf(stderr, "layers: HDF5 input only (-isHDF5)\n");
        return 1;
    }
    if (NTask > 1) {
        fprintf(stderr, "layers: run on a single MPI task\n");
        return 1;
    }
    if (hermite_mode(cfg) || hermite3_mode(cfg) || cfg->interp_frac != 0.0f) {
        fprintf(stderr, "layers: time interpolation is not supported\n");
        return 1;
    }

    snap_info_t info;
    if (read_snap_info(cfg->file_root, &info) != 0) return 1;

    int use_camera = (cfg->camera_file[0] != '\0');

    view_t base;
    memset(&base, 0, sizeof(base));
    double scale = (cfg->boxunits == 1 && info.box > 0) ? info.box : 1.0;
    base.centre[0] = cfg->xcen * scale;
    base.centre[1] = cfg->ycen * scale;
    base.centre[2] = cfg->zcen * scale;
    base.width  = cfg->lbox * scale;
    base.nx     = cfg->image_nx;
    base.ny     = cfg->image_ny;
    base.spin   = cfg->spin;
    base.tilt   = cfg->tilt;
    base.depth  = cfg->depth * scale;
    base.sphere = cfg->sphere * scale;
    if (base.nx <= 0 || base.ny <= 0 || (!use_camera && base.width <= 0)) {
        fprintf(stderr, "layers: need -lbox > 0 and a positive -image_size\n");
        return 1;
    }

    view_t *views = &base;
    int nviews = 1;
    double max_width = base.width;
    if (use_camera) {
        nviews = read_camera(cfg->camera_file, &base, scale, cfg->frame_first,
                             cfg->frame_last, &views, &max_width);
        if (nviews <= 0) {
            if (nviews == 0) fprintf(stderr, "layers: no camera frames selected\n");
            return 1;
        }
    }
    double max_height = max_width * base.ny / base.nx;

    /* A slab would change as the camera turns and zooms, so a camera path uses
     * a fixed sphere around the widest view unless -depth asks for a slab */
    if (use_camera && base.sphere <= 0 && base.depth <= 0)
        base.sphere = 0.5 * sqrt(max_width*max_width + max_height*max_height);

    for (int i = 0; i < nviews; i++) {
        view_t *v = &views[i];
        v->height = v->width * v->ny / v->nx;           /* square pixels */
        v->sphere = base.sphere;
        v->depth  = base.sphere > 0 ? 2.0 * base.sphere
                  : base.depth  > 0 ? base.depth : v->width;
    }

    /* Radius holding every view at any rotation, plus room for neighbours */
    double depth = base.depth > 0 ? base.depth : max_width;
    double rview = base.sphere > 0 ? base.sphere
                 : 0.5 * sqrt(max_width*max_width + max_height*max_height
                              + depth*depth);

    printf("layers: %d view(s) of %d x %d pixels, widest %g, %s %g, centre "
           "(%g, %g, %g)\n", nviews, base.nx, base.ny, max_width,
           base.sphere > 0 ? "sphere radius" : "depth",
           base.sphere > 0 ? base.sphere : views[0].depth,
           base.centre[0], base.centre[1], base.centre[2]);

    build_kernel_table();

    layer_t layers[MAX_TYPES];
    int nlayers = 0, status = 0, requested = 0;
    for (int type = 0; type < MAX_TYPES && status == 0; type++) {
        if (cfg->ptype_mask != -1 && !(cfg->ptype_mask & (1u << type))) continue;
        requested++;
        status = prepare_layer(cfg, &info, base.centre, LOAD_MARGIN * rview,
                               type, &layers[nlayers]);
        if (status == 0 && layers[nlayers].p.n > 0) nlayers++;
        else parts_free(&layers[nlayers].p);
    }
    if (status == 0 && nlayers == 0) {
        fprintf(stderr, "layers: none of the %d requested types has particles "
                "in the view\n", requested);
        status = -1;
    }

    /* "out.hdf5" becomes "out.0007.hdf5" for frame 7 of a camera path */
    char root[512];
    snprintf(root, sizeof(root), "%s", cfg->layers_file);
    size_t len = strlen(root);
    if (len > 5 && strcmp(root + len - 5, ".hdf5") == 0) root[len - 5] = '\0';

    for (int i = 0; i < nviews && status == 0; i++) {
        char path[600];
        if (use_camera)
            snprintf(path, sizeof(path), "%s.%04d.hdf5", root, views[i].frame);
        else
            snprintf(path, sizeof(path), "%s", cfg->layers_file);
        status = write_view(path, &info, &views[i], layers, nlayers);
    }

    for (int i = 0; i < nlayers; i++) parts_free(&layers[i].p);
    if (use_camera) free(views);
    return status ? 1 : 0;
}
