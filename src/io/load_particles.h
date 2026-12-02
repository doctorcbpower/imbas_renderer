/*
 * load_particles.h — snapshot reading and position interpolation.
 *
 * Two interpolation modes are available, both matching particles between
 * snapshots by ParticleID (HDF5 only):
 *
 *   load_particles_hermite()   — snap_a, snap_b.  Linear in time.
 *
 *   load_particles_hermite3()  — snap_prev, snap_a, snap_b [, snap_next].
 *                                Catmull-Rom cubic between snap_a and snap_b.
 *
 * Both functions write periodically-wrapped interpolated positions into
 * the caller-supplied (*x,*y,*z) pointers (allocated internally; the caller
 * frees them).
 *
 * Mode selection in cli_args_t:
 *   snap_prev, snap_a, snap_b set  →  hermite3_mode()  →  load_particles_hermite3()
 *   snap_a, snap_b set             →  hermite_mode()   →  load_particles_hermite()
 *   otherwise                      →  single-snapshot  →  load_particles()
 */

#ifndef LOAD_PARTICLES_H
#define LOAD_PARTICLES_H

#include "args.h"
#include "header.h"   /* struct sim_info */

/* ------------------------------------------------------------------ */
/* Header loading (shared by all paths)                                */
/* ------------------------------------------------------------------ */

int load_snapshot_header(cli_args_t      *cfg,
                         struct sim_info *header,
                         long long       *NumPart,
                         char            *filename_out,
                         int             *isDistributed_out);

/* ------------------------------------------------------------------ */
/* Single-snapshot path (legacy, linear extrapolation via velocity)    */
/* ------------------------------------------------------------------ */

int load_particles(const cli_args_t      *cfg,
                   const struct sim_info  *header,
                   const char             *filename,
                   float                **x,
                   float                **y,
                   float                **z,
                   int                  **ptype,
                   long long             *NumPartRead_out);

/* ------------------------------------------------------------------ */
/* Two snapshots (ID-matched, linear in time)                          */
/* ------------------------------------------------------------------ */

int load_particles_hermite(const cli_args_t      *cfg,
                           const struct sim_info  *header,
                           float                **x,
                           float                **y,
                           float                **z,
                           int                  **ptype,
                           long long             *NumPartRead_out);

/* ------------------------------------------------------------------ */
/* Three-snapshot Catmull-Rom Hermite (ID-matched)                     */
/* ------------------------------------------------------------------ */

int load_particles_hermite3(const cli_args_t      *cfg,
                            const struct sim_info  *header,
                            float                **x,
                            float                **y,
                            float                **z,
                            int                  **ptype,
                            long long             *NumPartRead_out);

#endif /* LOAD_PARTICLES_H */
