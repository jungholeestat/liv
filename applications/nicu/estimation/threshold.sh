#!/bin/sh
# Plain /bin/sh, NOT a login shell.  A login shell (bash -l) is refused on the
# PMACS compute nodes ("no direct access allowed").  `module` is already
# initialised for /bin/sh, so `module load` works without one.

### -- job name (single job, not an array) --
#BSUB -J nicu-threshold

### -- slots, all on one host --
#BSUB -n 8
#BSUB -R "span[hosts=1]"

### -- memory is enforced PER-JOB / PER-HOST (total across all workers) on this
### -- cluster, NOT per slot, despite the PMACS wiki wording.
#BSUB -R "rusage[mem=96GB]"
#BSUB -M 128GB

### -- email notifications (start + completion) --
#BSUB -u luke.keele@gmail.com
#BSUB -B
#BSUB -N

### -- NOTE: log/ must already exist at SUBMIT time -- LSF opens these files
### -- itself and will not create the directory.  Run once, before any bsub:
### --     mkdir -p results/applications/nicu/log results/applications/nicu/parts results/applications/nicu/routput
### -- output/error (%J = job id, %I = array index; written at job END, use bpeek) --
#BSUB -o results/applications/nicu/log/threshold-%J.out
#BSUB -e results/applications/nicu/log/threshold-%J.err

mkdir -p results/applications/nicu/log results/applications/nicu/parts results/applications/nicu/routput

# Keep BLAS/OpenMP single-threaded so they do not oversubscribe against ranger
# (which is pinned to LSB_DJOB_NUMPROC inside the application selection of utils/utils.R).
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

export NICU_DATA="${NICU_DATA:-applications/nicu/data/pa_data_overall.csv}"
export NICU_NSUB=0          # 0 = full data
export NICU_CHUNK=4000      # test rows per mu-prediction chunk (memory knob)
export NICU_SEED=234343

# R/4.4, NOT R/4.2: the 4.2 build links libreadline.so.6, absent on compute nodes.
module load R/4.4

# One drc() call at the full sample size: roughly 80-90 minutes on 8 threads.
Rscript applications/nicu/estimation/nicu-threshold.R

