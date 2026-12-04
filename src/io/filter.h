#ifndef FILTER_H
#define FILTER_H

/* What to keep while reading a snapshot in chunks */
typedef struct {
    double BoxSize;
    float  xc, yc, zc, lbox;   /* view cube                              */
    int    ptype_mask;         /* bit i: keep type i; -1: all            */
    int    subsample;          /* keep every Nth selected particle       */
    float  vel_scale;          /* x += vel_scale * v before selecting    */
} particle_filter_t;

/* Compact the selected particles to the front; returns how many */
long long filter_particles(float *x, float *y, float *z, int *ptype,
                           long long n, const particle_filter_t *f);

int read_hdf5_selected(const char *root, int NumFiles,
                       const particle_filter_t *flt,
                       float **x, float **y, float **z, int **ptype,
                       long long *n_kept);

#endif /* FILTER_H */
