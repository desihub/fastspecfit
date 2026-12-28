#!/bin/bash
#
# Start a Jupyter kernel with FastSpecFit at NERSC. This script is called from a
# kernel.json file; see jupyter-kernel.json. The version can be
#   main            the main branch
#   latest          the default (i.e., most recent) tagged version
#   4.0.0           a specific tagged version
#   /path/to/clone  a local git clone
#
# The kernel files use the copy of this script in
# /global/cfs/cdirs/desi/spectro/fastspecfit/software, so update that copy after
# changing this file.

version=$1
connection_file=$2

source /global/common/software/desi/desi_environment.sh main

if [[ "${version}" == "latest" ]]; then
    module load fastspecfit || exit 1
elif [[ -d "${version}/py/fastspecfit" ]]; then
    # the module sets the paths to the templates and photometry
    module load fastspecfit || exit 1
    export PATH=${version}/bin:${PATH}
    export PYTHONPATH=${version}/py:${PYTHONPATH}
else
    module load "fastspecfit/${version}" || exit 1
fi

exec python -m ipykernel -f "${connection_file}"
