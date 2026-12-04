#ifndef WTIME_H
#define WTIME_H

#include <time.h>

/* Elapsed seconds.  clock() would add up CPU time over all OpenMP threads. */
static inline double wtime(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

#endif /* WTIME_H */
