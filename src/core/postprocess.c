/*
 * postprocess.c — per-frame density map post-processing.
 *
 * Extracted from render_image.c.  See postprocess.h.
 */

#include "postprocess.h"

void postprocess_frame(float *data, int nx, int ny, float noise_floor_abs)
{
    int npix = nx * ny;

    /* -------------------------------------------------------------- */
    /* Noise floor                                                      */
    /*                                                                  */
    /* Must be done after MPI_Reduce(SUM) — not per-task — to avoid     */
    /* stripe artefacts at slab boundaries.  Empty pixels are left      */
    /* empty: they are real information about the particle sampling.    */
    /* -------------------------------------------------------------- */
    if (noise_floor_abs > 0.0f)
        for (int p = 0; p < npix; p++)
            if (data[p] < noise_floor_abs) data[p] = 0.0f;
}
