#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <hdf5.h>

#ifdef ENABLE_MPI
#include <mpi.h>
#endif

#include "header.h"
#include "filter.h"

/* ------------------------------------------------------------------ */
/* Helpers                                                              */
/* ------------------------------------------------------------------ */

/* Does root.0.hdf5 exist and belong to a snapshot of more than one file? */
static int has_parts(const char *root)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s.0.hdf5", root);
    FILE *fp = fopen(path, "r");
    if (!fp) return 0;
    fclose(fp);

    int n = 1;
    hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return 0;
    if (H5Aexists_by_name(f, "Header", "NumFilesPerSnapshot", H5P_DEFAULT) > 0) {
        hid_t a = H5Aopen_by_name(f, "Header", "NumFilesPerSnapshot",
                                  H5P_DEFAULT, H5P_DEFAULT);
        H5Aread(a, H5T_NATIVE_INT, &n);
        H5Aclose(a);
    }
    H5Fclose(f);
    return n > 1;
}

void check_input_filenames(char *filename, char *buffer, int isHDF5,
                            int *isDistributed)
{
    FILE *infile;

    if (isHDF5 == 1) {
        SnapFormat = 3;
        if (ThisTask == 0) {
            fprintf(stdout, "Assuming HDF5 input...\n");
            fflush(stdout);
        }
        sprintf(filename, "%s.hdf5", buffer);
    } else {
        sprintf(filename, "%s", buffer);
    }

    /* A split SWIFT snapshot also has a virtual root.hdf5 linking the parts.
     * Read the parts themselves whenever they exist and say there are several. */
    if (isHDF5 == 1 && has_parts(buffer)) {
        sprintf(filename, "%s.0.hdf5", buffer);
        *isDistributed = 1;
        if (ThisTask == 0) {
            fprintf(stdout, "Reading split snapshot: %s.N.hdf5\n", buffer);
            fflush(stdout);
        }
        return;
    }

    if ((infile = fopen(filename, "r")) == NULL) {
        if (isHDF5 == 1)
            sprintf(filename, "%s.0.hdf5", buffer);
        else
            sprintf(filename, "%s.0", buffer);

        if ((infile = fopen(filename, "r")) == NULL) {
            fprintf(stderr, "Error: cannot find input file '%s'\n", buffer);
#ifdef ENABLE_MPI
            MPI_Abort(MPI_COMM_WORLD, 1);
#endif
            exit(1);
        } else {
            fclose(infile);
            *isDistributed = 1;
            if (ThisTask == 0) {
                fprintf(stdout, "Assuming distributed files...\n");
                fflush(stdout);
            }
        }
    } else {
        fclose(infile);
        if (ThisTask == 0) {
            fprintf(stdout, "Filename: %s\n", filename);
            fflush(stdout);
        }
    }
}

/* ------------------------------------------------------------------ */
/* HDF5 header reader                                                   */
/*                                                                      */
/* Discovers num_types by probing which /PartTypeN groups exist, so    */
/* the code works with any number of species (Gadget-2 = 6,            */
/* SWIFT = 7, custom = anything).                                       */
/* ------------------------------------------------------------------ */

static hid_t hdf5_file, hdf5_headergrp, hdf5_grp;
static hid_t hdf5_attribute;
static hid_t hdf5_status;

/*
 * Probe how many /PartTypeN groups the file actually contains.
 * We try 0..MAX_PROBE-1 and return the highest index found + 1.
 * This handles both Gadget-2 (6 types) and formats with more or fewer.
 */
#define MAX_TYPE_PROBE 32
static int probe_num_types_hdf5(hid_t file_id)
{
    char buf[64];
    int num_types = 0;
    for (int i = 0; i < MAX_TYPE_PROBE; i++) {
        sprintf(buf, "/PartType%d", i);
        /* H5Lexists returns positive if the link exists */
        if (H5Lexists(file_id, buf, H5P_DEFAULT) > 0)
            num_types = i + 1;
    }
    /* Always return at least 1 to avoid zero-length allocations */
    return (num_types > 0) ? num_types : 1;
}

void read_hdf5_header(const char *filename, struct sim_info *header,
                       long long *NumPart)
{
    int i;

    hdf5_file      = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    hdf5_headergrp = H5Gopen(hdf5_file, "/Header");

    /* --- Discover actual number of types in this file --- */
    int num_types = probe_num_types_hdf5(hdf5_file);

    /*
     * NumPart_ThisFile is stored as an array whose length equals the
     * number of types the writer used.  Read it into a temporary
     * GADGET_MAX_TYPES-wide buffer to stay safe with legacy files,
     * then copy the relevant prefix into the dynamically-sized header.
     */
    unsigned long long tmp_npart[MAX_TYPE_PROBE] = {0};

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_ThisFile");
    /* Read as many entries as the attribute contains */
    hid_t aspace = H5Aget_space(hdf5_attribute);
    hsize_t nelem;
    H5Sget_simple_extent_dims(aspace, &nelem, NULL);
    H5Sclose(aspace);
    /* num_types from probe may differ from attribute length; use the
       attribute length as the authoritative type count */
    num_types = (int)nelem;
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_ULLONG, tmp_npart);
    hdf5_status = H5Aclose(hdf5_attribute);

    sim_info_alloc(header, num_types);

    for (i = 0; i < num_types; i++) {
        header->npart[i] = (long long)tmp_npart[i];
        if (ThisTask == 0) {
            fprintf(stdout, "Species %d : n_in_file %lld\n", i, header->npart[i]);
            fflush(stdout);
        }
    }

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumFilesPerSnapshot");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_INT, &(header->NumFiles));
    hdf5_status = H5Aclose(hdf5_attribute);

    /* Snapshot totals: NumPart_Total holds the low 32 bits (or, from some
       writers, the full count) and NumPart_Total_HighWord the rest */
    unsigned long long low[MAX_TYPE_PROBE]  = {0};
    unsigned long long high[MAX_TYPE_PROBE] = {0};
    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total");
    hdf5_status    = H5Aread(hdf5_attribute, H5T_NATIVE_ULLONG, low);
    hdf5_status    = H5Aclose(hdf5_attribute);
    if (H5Aexists(hdf5_headergrp, "NumPart_Total_HighWord") > 0) {
        hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total_HighWord");
        hdf5_status    = H5Aread(hdf5_attribute, H5T_NATIVE_ULLONG, high);
        hdf5_status    = H5Aclose(hdf5_attribute);
    }
    for (i = 0; i < num_types; i++) {
        unsigned long long n = low[i];
        if (n <= 0xFFFFFFFFULL) n += high[i] << 32;
        header->nall[i] = (long long)n;
        *NumPart += header->nall[i];
    }
    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Redshift");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &(header->redshift));
    hdf5_status = H5Aclose(hdf5_attribute);

    header->time = 1.0 / (1.0 + header->redshift);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "BoxSize");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &(header->BoxSize));
    hdf5_status = H5Aclose(hdf5_attribute);

    hdf5_status = H5Gclose(hdf5_headergrp);
    hdf5_status = H5Fclose(hdf5_file);
}

/* ------------------------------------------------------------------ */
/* Gadget binary header reader                                          */
/*                                                                      */
/* The Gadget binary header block is always 256 bytes and stores       */
/* exactly GADGET_MAX_TYPES (6) entries for npart, massarr, nall.      */
/* After reading we count how many of those type slots are non-zero    */
/* and set header->num_types accordingly.                               */
/* ------------------------------------------------------------------ */
void read_gadget_binary_header(const char *filename, struct sim_info *header,
                                long long *NumPart)
{
    int i;
    
    long long NumPartInFile=0;
    
    FILE *infile;
    long long fileoffset;
    int dummy;

    /* Temporary fixed-width buffers matching the on-disk layout */
    int    tmp_npart  [GADGET_MAX_TYPES] = {0};
    double tmp_massarr[GADGET_MAX_TYPES] = {0};
    int    tmp_nall   [GADGET_MAX_TYPES] = {0};

    infile = fopen(filename, "r");
    fread(&dummy, sizeof(int), 1, infile);
    SnapFormat = (dummy == 8) ? 2 : 1;
    rewind(infile);

    fileoffset = (SnapFormat == 2)
        ? sizeof(int) + 4 * sizeof(char) + 2 * sizeof(int) + sizeof(int)
        : sizeof(int);

    fseek(infile, fileoffset, SEEK_SET);
    fread(tmp_npart, sizeof(int), GADGET_MAX_TYPES, infile);

    fileoffset += GADGET_MAX_TYPES * sizeof(int);
    fseek(infile, fileoffset, SEEK_SET);
    fread(tmp_massarr, sizeof(double), GADGET_MAX_TYPES, infile);

    double tmp_time;
    fread(&tmp_time, sizeof(double), 1, infile);
    header->time = tmp_time;

    fileoffset += GADGET_MAX_TYPES * sizeof(double)
                + 2 * sizeof(double)
                + 2 * sizeof(int);
    fseek(infile, fileoffset, SEEK_SET);
    fread(tmp_nall, sizeof(int), GADGET_MAX_TYPES, infile);

    fileoffset += 7 * sizeof(int);
    fseek(infile, fileoffset, SEEK_SET);
    fread(&(header->NumFiles), sizeof(int),    1, infile);
    fread(&(header->BoxSize),  sizeof(double), 1, infile);

    fclose(infile);

    /*
     * Determine num_types: count how many type slots have any particles
     * in either npart or nall.  Fall back to GADGET_MAX_TYPES if all
     * are zero (shouldn't happen with a valid file).
     */
    int num_types = 0;
    for (i = 0; i < GADGET_MAX_TYPES; i++)
        if (tmp_npart[i] > 0 || tmp_nall[i] > 0)
            num_types = i + 1;
    if (num_types == 0) num_types = GADGET_MAX_TYPES;

    sim_info_alloc(header, num_types);

    for (i = 0; i < num_types; i++) {
        header->npart  [i] = tmp_npart  [i];
        header->nall   [i] = tmp_nall   [i];
        header->massarr[i] = tmp_massarr[i];
        NumPartInFile      += tmp_npart[i];

        if (ThisTask == 0) {
            fprintf(stdout,
                    "Species %d : n_in_file %lld, n_in_snapshot %lld\n",
                    i, header->npart[i], header->nall[i]);
            fflush(stdout);
        }
        *NumPart += header->nall[i];
    }
}

/* ------------------------------------------------------------------ */
/* HDF5 particle reader                                                 */
/*                                                                      */
/* Iterates over all /PartTypeN groups that actually exist in the file, */
/* so it naturally handles any number of types.                         */
/* ------------------------------------------------------------------ */

/*
 * Read rows [start, start+count) of an ntot x 3 dataset into three arrays.
 * Returns 0 on success, -1 if the dataset is missing or cannot be read.
 */
static int read_vector3(hid_t grp, const char *name, hsize_t ntot,
                        hsize_t start, hsize_t count,
                        float *a, float *b, float *c)
{
    if (H5Lexists(grp, name, H5P_DEFAULT) <= 0) return -1;

    hsize_t dims[2]   = {ntot, 3};
    hsize_t sel[2]    = {count, 3};
    hsize_t offset[2] = {start, 0};

    float *buf = (float *)malloc(3 * sizeof(float) * (count > 0 ? count : 1));
    if (!buf) return -1;

    hid_t dataset = H5Dopen(grp, name);
    hid_t infile  = H5Screate_simple(2, dims, NULL);
    hid_t inmem   = H5Screate_simple(2, sel,  NULL);
    H5Sselect_hyperslab(infile, H5S_SELECT_SET, offset, NULL, sel, NULL);

    herr_t status = H5Dread(dataset, H5T_NATIVE_FLOAT, inmem, infile,
                            H5P_DEFAULT, buf);

    for (hsize_t j = 0; status >= 0 && j < count; j++) {
        a[j] = buf[3*j];
        b[j] = buf[3*j + 1];
        c[j] = buf[3*j + 2];
    }

    H5Sclose(inmem);
    H5Sclose(infile);
    H5Dclose(dataset);
    free(buf);
    return (status < 0) ? -1 : 0;
}

/* Read elements [start, start+count) of the ParticleIDs dataset. */
static int read_ids(hid_t grp, hsize_t ntot, hsize_t start, hsize_t count,
                    unsigned long long *ids)
{
    if (H5Lexists(grp, "ParticleIDs", H5P_DEFAULT) <= 0) return -1;

    hid_t dataset = H5Dopen(grp, "ParticleIDs");
    hid_t infile  = H5Screate_simple(1, &ntot,  NULL);
    hid_t inmem   = H5Screate_simple(1, &count, NULL);
    H5Sselect_hyperslab(infile, H5S_SELECT_SET, &start, NULL, &count, NULL);

    herr_t status = H5Dread(dataset, H5T_NATIVE_ULLONG, inmem, infile,
                            H5P_DEFAULT, ids);

    H5Sclose(inmem);
    H5Sclose(infile);
    H5Dclose(dataset);
    return (status < 0) ? -1 : 0;
}

/* Rows of /PartTypeN/Coordinates, or 0 if the file has no such particles */
static hsize_t coordinate_rows(hid_t file, const char *groupname)
{
    if (H5Lexists(file, groupname, H5P_DEFAULT) <= 0) return 0;
    hid_t g = H5Gopen(file, groupname);
    hsize_t dims[2] = {0, 0};
    if (H5Lexists(g, "Coordinates", H5P_DEFAULT) > 0) {
        hid_t d = H5Dopen(g, "Coordinates");
        hid_t sp = H5Dget_space(d);
        if (H5Sget_simple_extent_ndims(sp) == 2)
            H5Sget_simple_extent_dims(sp, dims, NULL);
        H5Sclose(sp);
        H5Dclose(d);
    }
    H5Gclose(g);
    return dims[0];
}

/*
 * Append particles to the output arrays, starting at *NThisTask.
 *
 *   vx,vy,vz     NULL to skip velocities
 *   partid       NULL to skip ParticleIDs
 *   split_tasks  non-zero: each MPI task reads its own share;
 *                zero: every task reads the whole snapshot
 *
 * Returns 0 on success, -1 if a requested dataset could not be read.
 */
int read_particles_from_hdf5(const char *temp, float *x, float *y, float *z,
                             float *vx, float *vy, float *vz,
                             unsigned long long *partid,
                             int *ptype, int NumFiles, int split_tasks,
                             long long *NThisTask)
{
    int i, nfile;
    char filename[1024], groupname[64];

    for (nfile = 0; nfile < NumFiles; nfile++) {
        if (NumFiles > 1)
            snprintf(filename, sizeof(filename), "%s.%d.hdf5", temp, nfile);
        else
            snprintf(filename, sizeof(filename), "%s.hdf5", temp);

        hdf5_file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (hdf5_file < 0) {
            fprintf(stderr, "read_particles_from_hdf5: cannot open '%s'\n",
                    filename);
            return -1;
        }

        /* Loop over every type present in this file */
        for (i = 0; i < MAX_TYPE_PROBE; i++) {
            sprintf(groupname, "/PartType%d", i);
            hsize_t ntot = coordinate_rows(hdf5_file, groupname);
            if (ntot == 0) continue;

            long long base = *NThisTask;
            hsize_t start  = split_tasks ? (ntot * ThisTask) / NTask : 0;
            hsize_t end    = split_tasks ? (ntot * (ThisTask + 1)) / NTask : ntot;
            hsize_t count  = end - start;

            hdf5_grp = H5Gopen(hdf5_file, groupname);

            int failed = read_vector3(hdf5_grp, "Coordinates", ntot, start,
                                      count, x + base, y + base, z + base);
            if (!failed && vx)
                failed = read_vector3(hdf5_grp, "Velocities", ntot, start,
                                      count, vx + base, vy + base, vz + base);
            if (!failed && partid)
                failed = read_ids(hdf5_grp, ntot, start, count, partid + base);

            hdf5_status = H5Gclose(hdf5_grp);

            if (failed) {
                fprintf(stderr, "read_particles_from_hdf5: failed to read "
                        "%s in '%s'\n", groupname, filename);
                H5Fclose(hdf5_file);
                return -1;
            }

            for (hsize_t j = 0; j < count; j++)
                ptype[base + j] = i;

            *NThisTask += count;
        }
        hdf5_status = H5Fclose(hdf5_file);
    }

    fflush(stdout);
    return 0;
}

static int grow(void **p, size_t size)
{
    void *q = realloc(*p, size);
    if (!q) return -1;
    *p = q;
    return 0;
}

/*
 * Read this task's share of a snapshot a chunk at a time, keeping only the
 * particles of the requested types inside the view (every `subsample`th of
 * them), so memory scales with what is drawn rather than with the snapshot.
 * Positions are shifted by vel_scale * velocity first when vel_scale != 0.
 * The arrays are allocated here.  Returns 0 on success.
 */
#define CHUNK_ROWS (1ULL << 22)

int read_hdf5_selected(const char *root, int NumFiles,
                       const particle_filter_t *flt,
                       float **x, float **y, float **z, int **ptype,
                       long long *n_kept)
{
    long long n = 0, cap = 0, n_match = 0;
    int status = -1;
    int step = flt->subsample > 1 ? flt->subsample : 1;
    hid_t file = -1, grp = -1;

    float *cx = malloc(CHUNK_ROWS * sizeof(float));
    float *cy = malloc(CHUNK_ROWS * sizeof(float));
    float *cz = malloc(CHUNK_ROWS * sizeof(float));
    int   *ct = malloc(CHUNK_ROWS * sizeof(int));
    float *vx = NULL, *vy = NULL, *vz = NULL;
    if (flt->vel_scale != 0.0f) {
        vx = malloc(CHUNK_ROWS * sizeof(float));
        vy = malloc(CHUNK_ROWS * sizeof(float));
        vz = malloc(CHUNK_ROWS * sizeof(float));
        if (!vx || !vy || !vz) goto nomem;
    }
    *x = *y = *z = NULL;
    *ptype = NULL;
    if (!cx || !cy || !cz || !ct) goto nomem;

    for (int nfile = 0; nfile < NumFiles; nfile++) {
        char filename[1024], groupname[64];
        if (NumFiles > 1)
            snprintf(filename, sizeof(filename), "%s.%d.hdf5", root, nfile);
        else
            snprintf(filename, sizeof(filename), "%s.hdf5", root);

        file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file < 0) {
            fprintf(stderr, "Error: cannot open '%s'\n", filename);
            goto done;
        }

        for (int type = 0; type < (int)(sizeof(int) * 8); type++) {
            if (flt->ptype_mask != -1 &&
                !((unsigned)flt->ptype_mask & (1u << type))) continue;
            sprintf(groupname, "/PartType%d", type);
            hsize_t ntot = coordinate_rows(file, groupname);
            if (ntot == 0) continue;

            hsize_t start = (ntot * ThisTask) / NTask;
            hsize_t end   = (ntot * (ThisTask + 1)) / NTask;
            grp = H5Gopen(file, groupname);

            for (hsize_t off = start; off < end; off += CHUNK_ROWS) {
                hsize_t count = end - off < CHUNK_ROWS ? end - off : CHUNK_ROWS;
                if (read_vector3(grp, "Coordinates", ntot, off, count, cx, cy, cz) ||
                    (vx && read_vector3(grp, "Velocities", ntot, off, count,
                                        vx, vy, vz))) {
                    fprintf(stderr, "Error: failed to read %s in '%s'\n",
                            groupname, filename);
                    goto done;
                }
                for (hsize_t i = 0; i < count; i++) {
                    ct[i] = type;
                    if (vx) {
                        cx[i] += flt->vel_scale * vx[i];
                        cy[i] += flt->vel_scale * vy[i];
                        cz[i] += flt->vel_scale * vz[i];
                    }
                }

                long long m = filter_particles(cx, cy, cz, ct, (long long)count, flt);

                for (long long i = 0; i < m; i++) {
                    if (n_match++ % step) continue;
                    if (n == cap) {
                        cap = cap ? cap + cap / 2 : (long long)CHUNK_ROWS;
                        if (grow((void **)x, cap * sizeof(float)) ||
                            grow((void **)y, cap * sizeof(float)) ||
                            grow((void **)z, cap * sizeof(float)) ||
                            grow((void **)ptype, cap * sizeof(int)))
                            goto nomem;
                    }
                    (*x)[n] = cx[i];
                    (*y)[n] = cy[i];
                    (*z)[n] = cz[i];
                    (*ptype)[n] = ct[i];
                    n++;
                }
            }
            H5Gclose(grp);
            grp = -1;
        }
        H5Fclose(file);
        file = -1;

        if (ThisTask == 0 && NumFiles > 1) {
            printf("  file %d/%d read, %lld particles kept\n",
                   nfile + 1, NumFiles, n);
            fflush(stdout);
        }
    }

    /* so that callers always get valid pointers */
    if (cap == 0 &&
        (grow((void **)x, sizeof(float)) || grow((void **)y, sizeof(float)) ||
         grow((void **)z, sizeof(float)) || grow((void **)ptype, sizeof(int))))
        goto nomem;

    *n_kept = n;
    status = 0;
    goto done;

nomem:
    fprintf(stderr, "Error: task %d out of memory after keeping %lld particles."
            " Use -subsample, a smaller -lbox or more memory.\n", ThisTask, n);
done:
    if (grp >= 0) H5Gclose(grp);
    if (file >= 0) H5Fclose(file);
    free(cx); free(cy); free(cz); free(ct);
    free(vx); free(vy); free(vz);
    if (status != 0) {
        free(*x); free(*y); free(*z); free(*ptype);
        *x = *y = *z = NULL;
        *ptype = NULL;
    }
    return status;
}

/* ------------------------------------------------------------------ */
/* Gadget binary particle reader                                        */
/*                                                                      */
/* Uses header->num_types for all loops instead of the hard-coded 6.   */
/* ------------------------------------------------------------------ */
void read_particles_from_gadget_binary(const char *temp, float *x, float *y,
                                       float *z, int *ptype, int NumFiles,
                                       long long *NThisTask)
{
    int i, j, nfile;
    float pos[3];
    unsigned long long *pid;
    int tmp_npart[GADGET_MAX_TYPES];
    char filename[256];
    long long NumPartInFile, fileoffset;
    FILE *infile;
    int blksize;

    *NThisTask = 0;

    for (nfile = 0; nfile < NumFiles; nfile++) {
        if (NumFiles > 1)
            sprintf(filename, "%s.%d", temp, nfile);
        else
            sprintf(filename, "%s", temp);

        infile = fopen(filename, "r");
        fread(&blksize, sizeof(int), 1, infile);
        SnapFormat = (blksize == 8) ? 2 : 1;
        rewind(infile);

        fileoffset = (SnapFormat == 2)
            ? sizeof(int) + 4 * sizeof(char) + 2 * sizeof(int) + sizeof(int)
            : sizeof(int);

        fseek(infile, fileoffset, SEEK_SET);

        NumPartInFile = 0;
        memset(tmp_npart, 0, sizeof(tmp_npart));
        fread(tmp_npart, sizeof(int), GADGET_MAX_TYPES, infile);
        for (i = 0; i < GADGET_MAX_TYPES; i++)
            NumPartInFile += tmp_npart[i];

        /* Skip over the rest of the 256-byte header block plus its
           Fortran record delimiters, then the SnapFormat-2 block
           descriptor if present */
        fileoffset += 256 + sizeof(int);
        if (SnapFormat == 2)
            fileoffset += sizeof(int) + 4 * sizeof(char)
                        + 2 * sizeof(int) + sizeof(int);

        fseek(infile, fileoffset, SEEK_SET);

        fprintf(stdout, "Reading %lld particles from %s on Task %d...\n",
                NumPartInFile, filename, ThisTask);
        fflush(stdout);

        /* Seek to this task's share of the position block */
        fileoffset += (long long)3 * ThisTask
                      * (NumPartInFile / NTask) * sizeof(float);
        fseek(infile, fileoffset, SEEK_SET);

        long long local_n = NumPartInFile / NTask;
        pid = (unsigned long long *)malloc(
                  (local_n + 1) * sizeof(unsigned long long));

        for (i = (int)(ThisTask * local_n);
             i < (int)((ThisTask + 1) * local_n); i++) {
            fread(&pos, 3 * sizeof(float), 1, infile);
            x[*NThisTask] = pos[0];
            y[*NThisTask] = pos[1];
            z[*NThisTask] = pos[2];
            pid[*NThisTask - ThisTask * local_n] = i;
            (*NThisTask)++;
        }

        /*
         * Assign particle types: build a cumulative count array from
         * tmp_npart (only up to GADGET_MAX_TYPES, which is what's in
         * the binary file), then determine which type each particle
         * belongs to.
         */
        long long counts[GADGET_MAX_TYPES];
        long long running = 0;
        for (j = 0; j < GADGET_MAX_TYPES; j++) {
            running      += tmp_npart[j];
            counts[j]     = running;
        }

        long long local_count = *NThisTask - ThisTask * local_n;
        for (j = 0; j < (int)local_count; j++) {
            int t = 0;
            while (t < GADGET_MAX_TYPES - 1 && counts[t] <= (long long)pid[j])
                t++;
            ptype[ThisTask * local_n + j] = t;
        }

        free(pid);
        fclose(infile);
    }
}
