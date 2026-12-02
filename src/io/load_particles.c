/*
 * load_particles.c — snapshot reading and position interpolation.
 *
 * Contains:
 *   load_snapshot_header()      — filename resolution, header read, boxunits scaling
 *   load_particles()            — single snapshot, optional velocity extrapolation
 *   load_particles_hermite()    — 2 snapshots, linear in time, ID-matched
 *   load_particles_hermite3()   — 3 or 4 snapshots, Catmull-Rom, ID-matched
 *
 * Two snapshots
 * -------------
 * With only the two end positions the tangents can only be the displacement
 * between them, and a cubic Hermite curve with those tangents is a straight
 * line.  Use 3 or 4 snapshots for curved trajectories.
 *
 * Velocities are not used for interpolation: SWIFT outputs peculiar velocities
 * in km/s, and converting them to comoving position units needs H(a) and the
 * internal time unit.
 *
 * Catmull-Rom (3 or 4 snapshots)
 * ------------------------------
 *   m0 = (xB - xPrev) / 2      tangent at A
 *   m1 = (xNext - xA) / 2      tangent at B (4 snapshots)
 *      = (xB - xA)             one-sided  (3 snapshots)
 *
 * Velocity is continuous across intervals only with 4 snapshots.  The tangents
 * assume the snapshots are equally spaced in time.
 *
 * Periodic boundaries
 * -------------------
 * Displacements between neighbouring snapshots are wrapped into (-L/2, +L/2]
 * and interpolated positions are wrapped back into [0, L).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "load_particles.h"
#include "args.h"
#include "io.h"
#include "globals.h"   /* ThisTask */

/* ================================================================== */
/* Internal helpers                                                     */
/* ================================================================== */

static int alloc_particle_arrays(long long n,
                                 float **x, float **y, float **z, int **ptype)
{
    *x     = (float *)malloc(sizeof(float) * n);
    *y     = (float *)malloc(sizeof(float) * n);
    *z     = (float *)malloc(sizeof(float) * n);
    *ptype = (int   *)malloc(sizeof(int)   * n);
    if (!*x || !*y || !*z || !*ptype) {
        fprintf(stderr, "load_particles: malloc failed for position arrays\n");
        free(*x); free(*y); free(*z); free(*ptype);
        *x = *y = *z = NULL; *ptype = NULL;
        return -1;
    }
    return 0;
}

static int alloc_velocity_arrays(long long n,
                                 float **vx, float **vy, float **vz)
{
    *vx = (float *)malloc(sizeof(float) * n);
    *vy = (float *)malloc(sizeof(float) * n);
    *vz = (float *)malloc(sizeof(float) * n);
    if (!*vx || !*vy || !*vz) {
        fprintf(stderr, "load_particles: malloc failed for velocity arrays\n");
        free(*vx); free(*vy); free(*vz);
        *vx = *vy = *vz = NULL;
        return -1;
    }
    return 0;
}

static long long count_header_particles(const struct sim_info *header)
{
    long long n = 0;
    for (int t = 0; t < header->num_types; t++)
        n += header->nall[t];
    return n;
}

/* Wrap position into [0, L) */
static inline float wrap_pos(float p, float L)
{
    if (p <  0.0f) p += L;
    if (p >= L)    p -= L;
    return p;
}

/* Wrap displacement into (-L/2, +L/2] */
static inline float wrap_disp(float d, float half, float L)
{
    if (d >  half) d -= L;
    if (d < -half) d += L;
    return d;
}

/* ================================================================== */
/* Radix sort helpers for 64-bit ParticleID matching                   */
/* ================================================================== */

/*
 * id_index_t — pairs a ParticleID with its original array index.
 * We sort an array of these by ID, then use the stored index to
 * reorder the position arrays — avoids touching the (large) float
 * arrays during the sort itself.
 */
typedef struct {
    uint64_t id;
    uint32_t idx;   /* original index; safe for up to 4G particles */
} id_index_t;

/*
 * radix_sort_id_index() — stable 8-pass radix sort on the 64-bit id field.
 *
 * Sorts arr[0..n-1] in ascending order of arr[i].id.
 * Uses a temporary buffer of the same size (allocated internally).
 * Returns 0 on success, -1 on malloc failure.
 *
 * Cost: O(8*n) passes, ~8n bytes working space.
 * For n=16M: ~128M iterations, ~128 MB working buffer, ~0.5 s.
 */
static int radix_sort_id_index(id_index_t *arr, long long n)
{
    id_index_t *tmp = (id_index_t *)malloc(sizeof(id_index_t) * n);
    if (!tmp) {
        fprintf(stderr, "radix_sort: malloc failed for %lld elements\n", n);
        return -1;
    }

    /* 8 passes of 8-bit radix sort (8 * 8 = 64 bits) */
    for (int pass = 0; pass < 8; pass++) {
        int shift = pass * 8;

        /* Count occurrences of each byte value */
        long long count[256] = {0};
        for (long long i = 0; i < n; i++)
            count[(arr[i].id >> shift) & 0xFF]++;

        /* Prefix sum → starting positions */
        long long pos[256];
        pos[0] = 0;
        for (int b = 1; b < 256; b++)
            pos[b] = pos[b-1] + count[b-1];

        /* Scatter into tmp */
        for (long long i = 0; i < n; i++) {
            int bucket = (arr[i].id >> shift) & 0xFF;
            tmp[pos[bucket]++] = arr[i];
        }

        /* Swap arr and tmp for next pass */
        id_index_t *swap = arr;
        arr = tmp;
        tmp = swap;

        /*
         * After an even number of swaps the result is back in the
         * original arr pointer.  After odd passes it is in tmp
         * (which now points to what was arr).  We track this with
         * the pass counter and do a final copy if needed.
         */
    }

    /* After 8 (even) passes the result is in the original arr buffer.
     * tmp now points to the working buffer — free it. */
    free(tmp);
    return 0;
}

/*
 * sort_ids() — return the (ID, array index) pairs of a snapshot sorted by ID,
 * or NULL on allocation failure.  The caller frees the result.
 */
static id_index_t *sort_ids(const uint64_t *ids, long long n)
{
    id_index_t *sorted = (id_index_t *)malloc(sizeof(id_index_t) * (n > 0 ? n : 1));
    if (!sorted) {
        fprintf(stderr, "sort_ids: malloc failed for %lld elements\n", n);
        return NULL;
    }
    for (long long i = 0; i < n; i++) {
        sorted[i].id  = ids[i];
        sorted[i].idx = (uint32_t)i;
    }
    if (radix_sort_id_index(sorted, n) != 0) {
        free(sorted);
        return NULL;
    }
    return sorted;
}

/*
 * read_and_match() — read a snapshot and reorder its positions to match the
 * array ordering of the reference snapshot.
 *
 * Parameters:
 *   snap_root    — HDF5 file root path
 *   isHDF5       — passed to the filename resolver
 *   ref_sorted   — sorted id_index_t array from the reference snapshot
 *   n_ref        — number of particles in the reference
 *   x_out etc.   — pre-allocated output arrays, length n_ref
 *   n_matched    — set to the number of IDs found in both snapshots
 *
 * The whole snapshot is read on every task, because a particle need not sit at
 * the same place in the file from one snapshot to the next.  The snapshot is
 * sized from its own header: gas and star counts differ between outputs.
 *
 * Particles present in the reference but absent in this snapshot
 * (e.g. converted gas particles) get ptype -1.
 *
 * Returns 0 on success, -1 on failure.
 */
static int read_and_match(const char *snap_root, int isHDF5,
                          const id_index_t *ref_sorted, long long n_ref,
                          float *x_out, float *y_out, float *z_out,
                          int *pt_out, long long *n_matched)
{
    char fname[1024] = "";
    int  isDist = 0;
    struct sim_info hdr;
    long long npart_hdr = 0;

    check_input_filenames(fname, (char *)snap_root, isHDF5, &isDist);
    memset(&hdr, 0, sizeof(hdr));
    read_hdf5_header(fname, &hdr, &npart_hdr);

    long long n_snap  = count_header_particles(&hdr);
    long long n_alloc = n_snap > 0 ? n_snap : 1;

    float    *xR  = (float    *)malloc(sizeof(float)    * n_alloc);
    float    *yR  = (float    *)malloc(sizeof(float)    * n_alloc);
    float    *zR  = (float    *)malloc(sizeof(float)    * n_alloc);
    int      *ptR = (int      *)malloc(sizeof(int)      * n_alloc);
    uint64_t *idR = (uint64_t *)malloc(sizeof(uint64_t) * n_alloc);
    id_index_t *sorted = NULL;
    long long nRead = 0;
    int status = -1;

    if (!xR || !yR || !zR || !ptR || !idR) {
        fprintf(stderr, "read_and_match: malloc failed\n");
        goto done;
    }

    if (read_particles_from_hdf5(snap_root, xR, yR, zR, NULL, NULL, NULL,
                                 (unsigned long long *)idR, ptR,
                                 hdr.NumFiles, 0, &nRead) != 0)
        goto done;

    sorted = sort_ids(idR, nRead);
    if (!sorted) goto done;

    *n_matched = 0;
    for (long long i = 0; i < n_ref; i++) {
        x_out[i] = y_out[i] = z_out[i] = 0.0f;
        pt_out[i] = -1;
    }

    /* Both arrays are sorted by ID: walk them with two pointers. */
    long long j = 0;
    for (long long i = 0; i < n_ref && j < nRead; i++) {
        uint64_t ref_id = ref_sorted[i].id;

        while (j < nRead && sorted[j].id < ref_id) j++;

        if (j < nRead && sorted[j].id == ref_id) {
            uint32_t src = sorted[j].idx;
            uint32_t dst = ref_sorted[i].idx;   /* reference array order */
            x_out[dst]  = xR[src];
            y_out[dst]  = yR[src];
            z_out[dst]  = zR[src];
            pt_out[dst] = ptR[src];
            (*n_matched)++;
            j++;
        }
    }

    if (ThisTask == 0) {
        fprintf(stdout, "  matched %lld / %lld particles from %s\n",
                *n_matched, n_ref, snap_root);
        fflush(stdout);
    }
    status = 0;

done:
    free(xR); free(yR); free(zR); free(ptR); free(idR); free(sorted);
    sim_info_free(&hdr);
    return status;
}

/*
 * read_reference() — read the left-endpoint snapshot (this task's share) into
 * newly allocated arrays and return its sorted ID list.
 */
static int read_reference(const cli_args_t *cfg, const struct sim_info *header,
                          float **x, float **y, float **z, int **ptype,
                          id_index_t **ref_sorted, long long *nRead)
{
    long long NumPart = count_header_particles(header);

    if (!cfg->isHDF5) {
        fprintf(stderr, "Snapshot interpolation requires HDF5 input (-isHDF5)\n");
        return -1;
    }

    if (alloc_particle_arrays(NumPart, x, y, z, ptype) != 0) return -1;

    uint64_t *ids = (uint64_t *)malloc(sizeof(uint64_t) * NumPart);
    if (!ids) {
        fprintf(stderr, "read_reference: malloc failed for IDs\n");
        goto fail;
    }

    if (ThisTask == 0) {
        fprintf(stdout, "Reading snapshot A (reference): %s\n", cfg->snap_a);
        fflush(stdout);
    }

    *nRead = 0;
    if (read_particles_from_hdf5(cfg->snap_a, *x, *y, *z, NULL, NULL, NULL,
                                 (unsigned long long *)ids, *ptype,
                                 header->NumFiles, 1, nRead) != 0)
        goto fail;

    *ref_sorted = sort_ids(ids, *nRead);
    if (!*ref_sorted) goto fail;

    free(ids);
    return 0;

fail:
    free(ids);
    free(*x); free(*y); free(*z); free(*ptype);
    *x = *y = *z = NULL; *ptype = NULL;
    return -1;
}

/* ================================================================== */
/* load_snapshot_header                                                 */
/* ================================================================== */

int load_snapshot_header(cli_args_t      *cfg,
                         struct sim_info *header,
                         long long       *NumPart,
                         char            *filename_out,
                         int             *isDistributed_out)
{
    const char *root = (hermite_mode(cfg) || hermite3_mode(cfg))
                     ? cfg->snap_a : cfg->file_root;
    check_input_filenames(filename_out, (char *)root, cfg->isHDF5, isDistributed_out);

    if (ThisTask == 0) {
        if (cfg->xcen > 0 || cfg->lbox > 0) {
            fprintf(stdout, "Centre: (%g|%g|%g)\n",
                    cfg->xcen, cfg->ycen, cfg->zcen);
            fprintf(stdout, "Box Length: %g\n", cfg->lbox);
        }
        fprintf(stdout, "Render configuration:\n");
        render_config_print(&cfg->rcfg);
        if (hermite3_mode(cfg))
            fprintf(stdout,
                    "Interpolation: Catmull-Rom Hermite\n"
                    "  snap_prev = %s\n  snap_a    = %s\n"
                    "  snap_b    = %s\n  snap_next = %s\n",
                    cfg->snap_prev,
                    cfg->snap_a, cfg->snap_b,
                    cfg->snap_next[0] ? cfg->snap_next : "(none — one-sided)");
        else if (hermite_mode(cfg))
            fprintf(stdout, "Interpolation: Hermite (snap_a=%s  snap_b=%s)\n",
                    cfg->snap_a, cfg->snap_b);
        fprintf(stdout, "Reading header...\n");
        fflush(stdout);
    }

    if (cfg->isHDF5)
        read_hdf5_header(filename_out, header, NumPart);
    else
        read_gadget_binary_header(filename_out, header, NumPart);

    if (ThisTask == 0) {
        fprintf(stdout, "Number of particle types in file: %d\n",
                header->num_types);
        for (int i = 0; i < (int)(sizeof(int) * 8); i++) {
            if (cfg->ptype_mask != -1 && !(cfg->ptype_mask & (1 << i)))
                continue;
            if (i >= header->num_types || header->nall[i] == 0)
                fprintf(stdout,
                        "Warning: type %d requested but not present\n", i);
        }
        fflush(stdout);
    }

    if (header->BoxSize == 0)
        header->BoxSize = 1.e6;
    else if (cfg->boxunits == 1) {
        cfg->xcen *= header->BoxSize;
        cfg->ycen *= header->BoxSize;
        cfg->zcen *= header->BoxSize;
        cfg->lbox *= header->BoxSize;
    }

    if (ThisTask == 0) {
        fprintf(stdout, "Number of files: %d\n",       header->NumFiles);
        fprintf(stdout, "Number of particles: %lld\n", *NumPart);
        fprintf(stdout, "Time/Expansion Factor: %g\n", header->time);
        fflush(stdout);
    }
    return 0;
}

/* ================================================================== */
/* load_particles — single-snapshot, linear extrapolation (legacy)     */
/* ================================================================== */

int load_particles(const cli_args_t      *cfg,
                   const struct sim_info  *header,
                   const char             *filename,
                   float                **x,
                   float                **y,
                   float                **z,
                   int                  **ptype,
                   long long             *NumPartRead_out)
{
    long long NumPart = count_header_particles(header);

    if (alloc_particle_arrays(NumPart, x, y, z, ptype) != 0)
        return -1;

    int do_interp = (cfg->interp_frac != 0.0f && cfg->isHDF5);
    float *vx = NULL, *vy = NULL, *vz = NULL;
    if (do_interp) {
        if (alloc_velocity_arrays(NumPart, &vx, &vy, &vz) != 0) {
            free(*x); free(*y); free(*z); free(*ptype);
            return -1;
        }
    }

    if (ThisTask == 0) { fprintf(stdout, "Reading particles...\n"); fflush(stdout); }

    *NumPartRead_out = 0;
    if (cfg->isHDF5) {
        if (read_particles_from_hdf5(cfg->file_root, *x, *y, *z, vx, vy, vz,
                                     NULL,        /* partid not needed here */
                                     *ptype, header->NumFiles, 1,
                                     NumPartRead_out) != 0) {
            free(*x); free(*y); free(*z); free(*ptype);
            free(vx); free(vy); free(vz);
            *x = *y = *z = NULL; *ptype = NULL;
            return -1;
        }
    } else {
        read_particles_from_gadget_binary(cfg->file_root, *x, *y, *z, *ptype,
                                           header->NumFiles, NumPartRead_out);
    }

    fprintf(stdout, "NumPart: %llu\tNumPartRead: %llu\n",
            NumPart, *NumPartRead_out);
    fflush(stdout);

    if (do_interp) {
        float scale = (cfg->snap_dt > 0.0f)
                    ? cfg->interp_frac * cfg->snap_dt
                    : cfg->interp_frac;
        fprintf(stdout, "Linear interpolation: frac=%.4f  dt=%.4g  scale=%.4g\n",
                cfg->interp_frac, cfg->snap_dt, scale);
        fflush(stdout);
        for (long long k = 0; k < *NumPartRead_out; k++) {
            (*x)[k] += scale * vx[k];
            (*y)[k] += scale * vy[k];
            (*z)[k] += scale * vz[k];
        }
        free(vx); free(vy); free(vz);
    }
    return 0;
}

/* ================================================================== */
/* load_particles_hermite — 2-snapshot, ID-matched, linear             */
/* ================================================================== */

int load_particles_hermite(const cli_args_t      *cfg,
                           const struct sim_info  *header,
                           float                **x,
                           float                **y,
                           float                **z,
                           int                  **ptype,
                           long long             *NumPartRead_out)
{
    id_index_t *ref_sorted = NULL;
    long long nReadA = 0;

    /* Positions are interpolated in place in the snapshot A arrays */
    if (read_reference(cfg, header, x, y, z, ptype, &ref_sorted, &nReadA) != 0)
        return -1;

    long long n_alloc = nReadA > 0 ? nReadA : 1;
    float *xB = NULL, *yB = NULL, *zB = NULL;
    int   *ptB = NULL;
    long long nMatchB = 0;

    if (alloc_particle_arrays(n_alloc, &xB, &yB, &zB, &ptB) != 0 ||
        read_and_match(cfg->snap_b, cfg->isHDF5, ref_sorted, nReadA,
                       xB, yB, zB, ptB, &nMatchB) != 0) {
        free(ref_sorted);
        free(xB); free(yB); free(zB); free(ptB);
        free(*x); free(*y); free(*z); free(*ptype);
        *x = *y = *z = NULL; *ptype = NULL;
        return -1;
    }
    free(ref_sorted);

    float BoxSize = (float)header->BoxSize;
    float half    = 0.5f * BoxSize;
    float t       = cfg->interp_frac;

    if (ThisTask == 0) {
        fprintf(stdout, "Linear interpolation between snapshots: t=%.4f\n", t);
        fflush(stdout);
    }

    /* Particles missing from B stay at their snapshot A position */
    for (long long k = 0; k < nReadA; k++) {
        if (ptB[k] == -1) continue;

        float dx = wrap_disp(xB[k] - (*x)[k], half, BoxSize);
        float dy = wrap_disp(yB[k] - (*y)[k], half, BoxSize);
        float dz = wrap_disp(zB[k] - (*z)[k], half, BoxSize);

        (*x)[k] = wrap_pos((*x)[k] + t * dx, BoxSize);
        (*y)[k] = wrap_pos((*y)[k] + t * dy, BoxSize);
        (*z)[k] = wrap_pos((*z)[k] + t * dz, BoxSize);
    }

    *NumPartRead_out = nReadA;
    free(xB); free(yB); free(zB); free(ptB);
    return 0;
}

/* ================================================================== */
/* load_particles_hermite3 — 3 or 4-snapshot Catmull-Rom, ID-matched  */
/* ================================================================== */

/*
 * One coordinate of the cubic Hermite curve from A to B.  Displacements are
 * taken between neighbouring snapshots (so each can be wrapped periodically)
 * and the curve is evaluated relative to the position in A.
 *
 *   m0 = (xB - xP) / 2   tangent at A   (xB - xA if P is missing)
 *   m1 = (xN - xA) / 2   tangent at B   (xB - xA if N is missing)
 */
static inline float catmull_coord(float a, float b, float p, float n,
                                  int has_p, int has_n,
                                  float h10, float h01, float h11,
                                  float half, float BoxSize)
{
    float dB = wrap_disp(b - a, half, BoxSize);
    float m0 = dB, m1 = dB;

    if (has_p) {
        float dP = wrap_disp(a - p, half, BoxSize);        /* A - P */
        m0 = 0.5f * (dB + dP);
    }
    if (has_n) {
        float dN = wrap_disp(n - b, half, BoxSize);        /* N - B */
        m1 = 0.5f * (dB + dN);
    }
    return wrap_pos(a + h10 * m0 + h01 * dB + h11 * m1, BoxSize);
}

int load_particles_hermite3(const cli_args_t      *cfg,
                            const struct sim_info  *header,
                            float                **x,
                            float                **y,
                            float                **z,
                            int                  **ptype,
                            long long             *NumPartRead_out)
{
    /*
     * Snapshots:
     *   P = snap_prev  (always required)
     *   A = snap_a     (left  endpoint of interpolation interval)
     *   B = snap_b     (right endpoint of interpolation interval)
     *   N = snap_next  (optional; gives a centred tangent at B)
     *
     * A is read first and its ordering is the reference; P, B and N are
     * matched to it by ParticleID.  The result overwrites the A arrays.
     */
    int has_next = (cfg->snap_next[0] != '\0');

    if (ThisTask == 0) {
        fprintf(stdout,
                "Catmull-Rom interpolation: %s mode\n"
                "  P=%s\n  A=%s\n  B=%s\n  N=%s\n",
                has_next ? "4-snapshot" : "3-snapshot",
                cfg->snap_prev, cfg->snap_a, cfg->snap_b,
                has_next ? cfg->snap_next : "(none)");
        fflush(stdout);
    }

    id_index_t *ref_sorted = NULL;
    long long nReadA = 0;
    if (read_reference(cfg, header, x, y, z, ptype, &ref_sorted, &nReadA) != 0)
        return -1;

    long long n_alloc = nReadA > 0 ? nReadA : 1;
    float *xP = NULL, *yP = NULL, *zP = NULL;  int *ptP = NULL;
    float *xB = NULL, *yB = NULL, *zB = NULL;  int *ptB = NULL;
    float *xN = NULL, *yN = NULL, *zN = NULL;  int *ptN = NULL;
    long long nMatch = 0;
    int status = -1;

    if (alloc_particle_arrays(n_alloc, &xP, &yP, &zP, &ptP) != 0 ||
        read_and_match(cfg->snap_prev, cfg->isHDF5, ref_sorted, nReadA,
                       xP, yP, zP, ptP, &nMatch) != 0)
        goto done;

    if (alloc_particle_arrays(n_alloc, &xB, &yB, &zB, &ptB) != 0 ||
        read_and_match(cfg->snap_b, cfg->isHDF5, ref_sorted, nReadA,
                       xB, yB, zB, ptB, &nMatch) != 0)
        goto done;

    if (has_next &&
        (alloc_particle_arrays(n_alloc, &xN, &yN, &zN, &ptN) != 0 ||
         read_and_match(cfg->snap_next, cfg->isHDF5, ref_sorted, nReadA,
                        xN, yN, zN, ptN, &nMatch) != 0))
        goto done;

    float BoxSize = (float)header->BoxSize;
    float half    = 0.5f * BoxSize;

    float t  = cfg->interp_frac;
    float t2 = t * t, t3 = t2 * t;
    float h10 =       t3 - 2.0f*t2 + t;
    float h01 = -2.0f*t3 + 3.0f*t2;
    float h11 =       t3 -       t2;

    if (ThisTask == 0) {
        fprintf(stdout, "Catmull-Rom: t=%.4f\n", t);
        fflush(stdout);
    }

    for (long long k = 0; k < nReadA; k++) {
        if (ptB[k] == -1) continue;     /* gone by B: hold at A */

        int has_p = (ptP[k] != -1);
        int has_n = has_next && (ptN[k] != -1);

        (*x)[k] = catmull_coord((*x)[k], xB[k], xP[k], has_next ? xN[k] : 0.0f,
                                has_p, has_n, h10, h01, h11, half, BoxSize);
        (*y)[k] = catmull_coord((*y)[k], yB[k], yP[k], has_next ? yN[k] : 0.0f,
                                has_p, has_n, h10, h01, h11, half, BoxSize);
        (*z)[k] = catmull_coord((*z)[k], zB[k], zP[k], has_next ? zN[k] : 0.0f,
                                has_p, has_n, h10, h01, h11, half, BoxSize);
    }

    *NumPartRead_out = nReadA;
    status = 0;

done:
    free(ref_sorted);
    free(xP); free(yP); free(zP); free(ptP);
    free(xB); free(yB); free(zB); free(ptB);
    free(xN); free(yN); free(zN); free(ptN);
    if (status != 0) {
        free(*x); free(*y); free(*z); free(*ptype);
        *x = *y = *z = NULL; *ptype = NULL;
    }
    return status;
}
