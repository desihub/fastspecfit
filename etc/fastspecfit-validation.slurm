#!/bin/bash -l
#SBATCH --account=desi
#SBATCH --qos=regular
#SBATCH --constraint=cpu
#SBATCH --mail-user=jmoustakas@siena.edu
#SBATCH --mail-type=ALL
#SBATCH --nodes=2
#SBATCH --time=01:30:00
#SBATCH --job-name=fastspec-validation
#SBATCH --output=fastspec-validation-%j.log

# Fit the validation sample and merge the catalogs. Submit this script from the
# directory made by fastspecfit-validation.sh:
#
#   sbatch fastspecfit-validation.slurm         # full sample, DR9 photometry
#   sbatch fastspecfit-validation.slurm dr11    # main subset, DR11 photometry
#
# The results are in data-dr9 and data-dr11. If a job does not finish, submit it
# again to fit the remaining files.
#
# Set NTARGETS to fit only the first targets in each file, as a test; the
# results are then in, e.g., data-dr9-test.

# parse-fast-logs --joblogs uses the first and last lines of the output
echo "Starting ${SLURM_JOB_NAME} at $(date)"

phot=${1:-dr9}
mp=16                   # multiprocessing workers per MPI rank
specprod=loa
RUNDIR=${SLURM_SUBMIT_DIR}
N=${SLURM_JOB_NUM_NODES}
sample=${RUNDIR}/validation-sample-${specprod}.ecsv

# the empty argument is the (default) version; otherwise the script would use $1
source "${RUNDIR}/fastspecfit-env.sh" ""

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

# comma-separated list of the pixels in one or more subsets of the sample
pixels() {
    awk -v subsets=" $* " '!/^#/ && index(subsets, " "$1" ") {print $4}' "${sample}" | sort -nu | paste -sd,
}

# Every sv3 pixel is also in main, and the pixels of the main subset are not in
# sv3, so each of these selects exactly the files in the sample.
case "${phot}" in
    dr9)
        selections=("--survey=sv3,main --program=dark,bright --healpix=$(pixels sv3 main)"
                    "--survey=sv1 --program=dark --healpix=$(pixels sv1)")
        photoptions=""
        ;;
    dr11)
        selections=("--survey=main --program=dark,bright --healpix=$(pixels main)")
        photoptions="--fphotofile=${code}/data/legacysurvey-dr11.yaml"
        # also set the environment variable, which is recorded in the headers
        export FPHOTO_DIR=/dvs_ro/cfs/cdirs/desi/external/legacysurvey/dr11
        photoptions+=" --fphotodir=${FPHOTO_DIR}"
        ;;
    *)
        fail "Unrecognized photometry ${phot}; choose dr9 or dr11."
        ;;
esac

outdir=${RUNDIR}/data-${phot}
options=""
if [[ -n "${NTARGETS}" ]]; then
    outdir+=-test
    options+=" --ntargets=${NTARGETS}"
fi
args="--specprod=${specprod} --coadd-type=healpix --outdir-data=${outdir}"

# Warm up the Numba cache with one target, so that the ranks do not all compile.
echo "Warming up Numba cache on one rank..."
firstpixel=$(pixels main | cut -d, -f1)
srun --nodes=1 --ntasks=1 --cpus-per-task=2 --cpu-bind=cores \
    $mpiscript --specprod=${specprod} --coadd-type=healpix --survey=main --program=dark --healpix=${firstpixel} \
    --mp=1 --ntargets=1 --nmonte=0 --nompi --outdir-data=/tmp/fastspecfit-warmup --overwrite ${photoptions} \
    || fail "The warm-up failed."
echo "Warm-up complete."

ntasks=$(( 128 * N / mp ))
srun_args="--nodes=${N} --ntasks=${ntasks} --cpus-per-task=$(( mp * 2 )) --cpu-bind=none"
nfailed=0
for selection in "${selections[@]}"; do
    cmd="srun ${srun_args} ${mpiscript} ${args} ${selection} --mp=${mp} ${photoptions}${options}"
    echo "${cmd}"
    time ${cmd} || nfailed=$(( nfailed + 1 ))
done
[[ ${nfailed} -eq 0 ]] || fail "Some files were not fit, so the catalogs were not merged."

for selection in "${selections[@]}"; do
    cmd="srun --nodes=1 --ntasks=1 --cpus-per-task=32 --cpu-bind=none ${mpiscript} ${args} ${selection}"
    cmd+=" --mp=${mp} --nompi --merge --overwrite"
    echo "${cmd}"
    time ${cmd} || fail "The merge failed."
done

echo "SUCCESS: ${SLURM_JOB_NAME} done at $(date)"
