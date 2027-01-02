#!/bin/bash
# Set up a directory for fitting the validation samples with the latest commit of
# this checkout. Run it on a login node.
#
# Usage:
#   etc/fastspecfit-validation.sh [topdir]
#
# This makes $topdir/{commit} (e.g., 3.8.0-88-g97388f8, from git describe), by
# default in $PSCRATCH/fastspecfit/validation, with
#   code/                           clone of FastSpecFit, which does not change
#                                   if the original checkout does
#   fastspecfit-env.sh              environment, which uses code/
#   fastspecfit-validation.slurm    job script for Loa; see the instructions there
#   fastspecfit-validation-nevis.slurm    the same, for the 1b tiles in Nevis
#   validation-sample-{loa,nevis}.ecsv    pixels to fit
#
# Before running this script, update the versions of the DESI software in
# etc/fastspecfit-env.sh, and commit the changes.

set -e

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TOPDIR=${1:-${PSCRATCH}/fastspecfit/validation}

if [[ -n "$(git -C "${REPO}" status --porcelain --untracked-files=no)" ]]; then
    echo "WARNING: ${REPO} has uncommitted changes, which will not be used."
fi

RUNDIR=${TOPDIR}/$(git -C "${REPO}" describe --tags)
if [[ -e "${RUNDIR}" ]]; then
    echo "${RUNDIR} already exists; remove or rename it first."
    exit 1
fi
mkdir -p "${RUNDIR}"
cd "${RUNDIR}"
RUNDIR=$(pwd)

git clone --quiet "${REPO}" code
cp code/etc/{fastspecfit-env.sh,fastspecfit-validation{,-nevis}.slurm,validation-sample-{loa,nevis}.ecsv} .

cat >> fastspecfit-env.sh <<EOT

# Added by fastspecfit-validation.sh: use the clone in this directory instead of
# the FastSpecFit module.
export PATH=${RUNDIR}/code/bin:\$PATH
export PYTHONPATH=${RUNDIR}/code/py:\$PYTHONPATH
export NUMBA_CACHE_DIR=${RUNDIR}/numba-cache
mkdir -p "\${NUMBA_CACHE_DIR}"
EOT

# Write the version, which is recorded in the catalogs. The empty argument is the
# (default) version of the module; otherwise the script would use our $1.
source fastspecfit-env.sh "" > /dev/null 2>&1
cd code
VERSION=$(python -m setuptools_scm --force-write-version-files)

echo "Cloned FastSpecFit ${VERSION}. To fit the validation samples:"
echo "  cd ${RUNDIR}"
echo "  sbatch fastspecfit-validation.slurm"
echo "  sbatch fastspecfit-validation-nevis.slurm dr11"
