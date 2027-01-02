#!/bin/bash -l
#SBATCH --account=desi
#SBATCH --qos=regular
#SBATCH --constraint=cpu
#SBATCH --mail-user=jmoustakas@siena.edu
#SBATCH --mail-type=ALL
#SBATCH --nodes=1
#SBATCH --time=01:00:00
#SBATCH --job-name=fastspec-validation-nevis
#SBATCH --output=fastspec-validation-nevis-%j.log

# Fit the validation sample of the 1b tiles and merge the catalogs. This is for
# productions with uniqpix pixels (Nevis and Olympus); for Loa, use
# fastspecfit-validation.slurm. Submit this script from the directory made by
# fastspecfit-validation.sh:
#
#   sbatch fastspecfit-validation-nevis.slurm dr9
#   sbatch fastspecfit-validation-nevis.slurm dr11
#   sbatch fastspecfit-validation-nevis.slurm dr11 fastqso    # or fastphot
#
# The results are in data-dr9 and data-dr11. If a job does not finish, submit it
# again to fit the remaining files. Set NTARGETS to fit only the first targets in
# each file, as a test; the results are then in, e.g., data-dr9-test.

# parse-fast-logs --joblogs uses the first and last lines of the output
echo "Starting ${SLURM_JOB_NAME} at $(date)"

phot=${1:-dr11}         # dr9 or dr11
mode=${2:-fastspec}     # fastspec, fastqso, or fastphot
specprod=nevis          # change to olympus when it is ready
mp=16                   # multiprocessing workers per MPI rank

RUNDIR=${SLURM_SUBMIT_DIR}
sample=${RUNDIR}/validation-sample-nevis.ecsv
outdir=${RUNDIR}/data-${phot}${NTARGETS:+-test}

# the empty argument is the (default) version; otherwise the script would use $1
source "${RUNDIR}/fastspecfit-env.sh" ""
export FPHOTO_DIR=/dvs_ro/cfs/cdirs/desi/external/legacysurvey/${phot}

fail() {
    echo "$1"
    echo "FAILED: ${SLURM_JOB_NAME} done at $(date)"
    exit 1
}

# make sure that we use the clone in this directory
code=$(cd /tmp && python -c "import os, fastspecfit; print(os.path.dirname(fastspecfit.__file__))")
[[ "${code}" == "${RUNDIR}/code/py/fastspecfit" ]] || fail "Wrong copy of FastSpecFit: ${code}"
mpiscript=${RUNDIR}/code/bin/mpi-fastspecfit
$mpiscript --version

fphotofile=${code}/data/legacysurvey-${phot}.yaml
[[ -f "${fphotofile}" ]] || fail "Unrecognized photometry ${phot}; choose dr9 or dr11."

files="--specprod=${specprod} --coadd-type=uniqpix --survey=main --mode=${mode}"
fit="--fphotofile=${fphotofile} --fphotodir=${FPHOTO_DIR}"

# comma-separated list of the pixels in one program
pixels() {
    awk -v program="$1" '!/^#/ && $3 == program {print $4}' "${sample}" | paste -sd,
}

# Warm up the Numba cache with one target, so that the ranks do not all compile.
srun --nodes=1 --ntasks=1 --cpus-per-task=2 --cpu-bind=cores \
    $mpiscript ${files} --program=dark --uniqpix=$(pixels dark | cut -d, -f1) ${fit} \
    --mp=1 --ntargets=1 --nmonte=0 --nompi --outdir-data=/tmp/fastspecfit-warmup --overwrite \
    || fail "The warm-up failed."

# Fit dark and bright separately, because they have different pixels.
for program in dark bright; do
    time srun --ntasks=$(( 128 * SLURM_JOB_NUM_NODES / mp )) --cpus-per-task=$(( mp * 2 )) --cpu-bind=none \
        $mpiscript ${files} --program=${program} --uniqpix=$(pixels ${program}) ${fit} \
        --mp=${mp} --outdir-data=${outdir} ${NTARGETS:+--ntargets=${NTARGETS}} \
        || fail "Some ${program} files were not fit, so the catalogs were not merged."
done

for program in dark bright; do
    srun --nodes=1 --ntasks=1 --cpus-per-task=32 --cpu-bind=none \
        $mpiscript ${files} --program=${program} --uniqpix=$(pixels ${program}) \
        --mp=${mp} --outdir-data=${outdir} --nompi --merge --overwrite \
        || fail "The merge failed."
done

echo "SUCCESS: ${SLURM_JOB_NAME} done at $(date)"
