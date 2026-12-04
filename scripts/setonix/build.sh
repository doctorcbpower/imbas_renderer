#!/bin/bash
# Build imbas_renderer on Setonix.  Any make arguments are passed on, e.g.
#   scripts/setonix/build.sh ENABLE_MPI=1
#   PNG_HOME=/path/to/libpng YAML_HOME=/path/to/libyaml scripts/setonix/build.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
source scripts/setonix/env.sh

export PNG_HOME="${PNG_HOME:-${MYSOFTWARE:?set MYSOFTWARE or PNG_HOME}}"
export YAML_HOME="${YAML_HOME:-$PNG_HOME}"
[ -f "$PNG_HOME/include/png.h" ] || [ -f /usr/include/png.h ] ||
    { echo "png.h not found: set PNG_HOME" >&2; exit 1; }
[ -f "$YAML_HOME/include/yaml.h" ] || [ -f /usr/include/yaml.h ] ||
    { echo "yaml.h not found: set YAML_HOME" >&2; exit 1; }

make clean
make -j8 SYSTEM=Setonix "$@"
