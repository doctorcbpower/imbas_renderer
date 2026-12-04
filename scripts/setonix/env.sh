# Modules and settings shared by the Setonix scripts.  Check the versions with
# `module avail` and edit as needed; use the same modules to build and to run.
set +u   # the module system reads unset variables
module load hdf5/1.14.5-parallel-api-v112
set -u
