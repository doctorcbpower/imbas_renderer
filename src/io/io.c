#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <hdf5.h>

#ifdef ENABLE_MPI
#include <mpi.h>
#endif

#include "header.h"

/* ------------------------------------------------------------------ */
/* Helpers                                                              */
/* ------------------------------------------------------------------ */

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

    if ((infile = fopen(filename, "r")) == NULL) {
        if (isHDF5 == 1)
            sprintf(filename, "%s.0.hdf5", buffer);
        else
            sprintf(filename, "%s.0", buffer);

        if ((infile = fopen(filename, "r")) == NULL) {
            if (ThisTask == 0) {
                fprintf(stdout, "Error: cannot find input file\n");
                fflush(stdout);
            }
#ifdef ENABLE_MPI
            MPI_Finalize();
#endif
            exit(0);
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
    int i, j;
    long long NumPartInFile = 0;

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
    int tmp_npart[MAX_TYPE_PROBE] = {0};

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_ThisFile");
    /* Read as many ints as the attribute contains */
    hid_t aspace = H5Aget_space(hdf5_attribute);
    hsize_t nelem;
    H5Sget_simple_extent_dims(aspace, &nelem, NULL);
    H5Sclose(aspace);
    /* num_types from probe may differ from attribute length; use the
       attribute length as the authoritative type count */
    num_types = (int)nelem;
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_INT, tmp_npart);
    hdf5_status = H5Aclose(hdf5_attribute);

    sim_info_alloc(header, num_types);

    for (i = 0; i < num_types; i++) {
        header->npart[i] = tmp_npart[i];
        NumPartInFile    += tmp_npart[i];
        if (ThisTask == 0) {
            fprintf(stdout, "Species %d : n_in_file %d\n", i, header->npart[i]);
            fflush(stdout);
        }
    }

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumFilesPerSnapshot");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_INT, &(header->NumFiles));
    hdf5_status = H5Aclose(hdf5_attribute);

    if (header->NumFiles > 1) {
        hdf5_status = H5Gclose(hdf5_headergrp);
        hdf5_status = H5Fclose(hdf5_file);

        /* Sum NumPart across all sub-files */
        for (i = 0; i < header->NumFiles; i++) {
            hdf5_file      = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
            hdf5_headergrp = H5Gopen(hdf5_file, "/Header");

            hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_ThisFile");
            hdf5_status    = H5Aread(hdf5_attribute, H5T_NATIVE_INT, tmp_npart);
            hdf5_status    = H5Aclose(hdf5_attribute);

            for (j = 0; j < num_types; j++)
                *NumPart += tmp_npart[j];

            hdf5_status = H5Gclose(hdf5_headergrp);
            hdf5_status = H5Fclose(hdf5_file);
        }

        hdf5_file      = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
        hdf5_headergrp = H5Gopen(hdf5_file, "/Header");
    } else {
        *NumPart = NumPartInFile;
    }

    /* NumPart_Total length may differ from NumPart_ThisFile length in
       some writers; use the same tmp buffer approach. */
    unsigned int tmp_nall[MAX_TYPE_PROBE] = {0};
    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total");
    hdf5_status    = H5Aread(hdf5_attribute, H5T_NATIVE_UINT, tmp_nall);
    hdf5_status    = H5Aclose(hdf5_attribute);
    for (i = 0; i < num_types; i++)
        header->nall[i] = (int)tmp_nall[i];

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
                    "Species %d : n_in_file %d, n_in_snapshot %d\n",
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

    /* Per-file npart: size up to MAX_TYPE_PROBE */
    int tmp_npart[MAX_TYPE_PROBE];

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

        /* Read NumPart_ThisFile to know how many particles of each type */
        hdf5_headergrp = H5Gopen(hdf5_file, "/Header");
        hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_ThisFile");

        hid_t aspace = H5Aget_space(hdf5_attribute);
        hsize_t nelem;
        H5Sget_simple_extent_dims(aspace, &nelem, NULL);
        H5Sclose(aspace);

        int num_types_in_file = (int)nelem;
        memset(tmp_npart, 0, sizeof(tmp_npart));
        hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_INT, tmp_npart);
        hdf5_status = H5Aclose(hdf5_attribute);
        hdf5_status = H5Gclose(hdf5_headergrp);

        /* Loop over every type slot reported by the header */
        for (i = 0; i < num_types_in_file; i++) {
            if (tmp_npart[i] <= 0) continue;

            long long base = *NThisTask;
            hsize_t ntot   = (hsize_t)tmp_npart[i];
            hsize_t start  = split_tasks ? (ntot * ThisTask) / NTask : 0;
            hsize_t end    = split_tasks ? (ntot * (ThisTask + 1)) / NTask : ntot;
            hsize_t count  = end - start;

            sprintf(groupname, "/PartType%d", i);
            if (H5Lexists(hdf5_file, groupname, H5P_DEFAULT) <= 0) continue;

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
