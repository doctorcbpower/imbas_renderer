/*
 * postprocess.h — per-frame density map post-processing.
 *
 * Applied on the fully reduced global density map (after MPI_Reduce)
 * before colour mapping and PNG output.  Zeroes pixels below an absolute
 * noise floor, suppressing speckle from poorly sampled kernels.
 */

#ifndef POSTPROCESS_H
#define POSTPROCESS_H

/* Fraction of the lower colour level below which pixels are zeroed. */
#define NOISE_FLOOR_FRACTION 1.0e-4f

/*
 * postprocess_frame()
 *
 * Applies noise-floor zeroing in-place on `data` (nx × ny floats,
 * row-major).  Must be called only on task 0, after MPI reduction.
 */
void postprocess_frame(float *data, int nx, int ny, float noise_floor_abs);

#endif /* POSTPROCESS_H */
