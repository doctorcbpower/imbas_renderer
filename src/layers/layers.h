/*
 * layers.h — physical "layer" grids for offline colouring.
 *
 * For each selected particle type, writes the projected mass surface density
 * and the mass-weighted mean of a second quantity to an HDF5 file.
 */

#ifndef LAYERS_H
#define LAYERS_H

#include "args.h"

/* Run the layers mode described by cfg (cfg->layers_file set).
 * Returns 0 on success, non-zero on failure. */
int render_layers(const cli_args_t *cfg);

#endif /* LAYERS_H */
