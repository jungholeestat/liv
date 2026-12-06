#!/bin/sh
# Plain /bin/sh, NOT a login shell.  A login shell (bash -l) is refused on the
# PMACS compute nodes ("no direct access allowed").  `module` is already
# initialised for /bin/sh, so `module load` works without one.

### -- job name and array range --
#BSUB -J "nicu-est-lp[1-4]"

### -- slots, all on one host --
#BSUB -n 16
#BSUB -R "span[hosts=1]"

### -- memory is enforced PER-JOB / PER-HOST (total across all workers) on this
### -- cluster, NOT per slot, despite the PMACS wiki wording.
#BSUB -R "rusage[mem=64GB]"
#BSUB -M 96GB

### -- email notifications (start + completion) --
#BSUB -u luke.keele@gmail.com
#BSUB -B
#BSUB -N

### -- NOTE: log/ must already exist at SUBMIT time -- LSF opens these files
### -- itself and will not create the directory.  Run once, before any bsub:
### --     mkdir -p results/applications/nicu/log results/applications/nicu/parts results/applications/nicu/routput
### -- output/error (%J = job id, %I = array index; written at job END, use bpeek) --
#BSUB -o results/applications/nicu/log/est-lp-%J-%I.out
#BSUB -e results/applications/nicu/log/est-lp-%J-%I.err

mkdir -p results/applications/nicu/log results/applications/nicu/parts results/applications/nicu/routput

# Keep BLAS/OpenMP single-threaded so they do not oversubscribe against ranger
# (which is pinned to LSB_DJOB_NUMPROC inside the application selection of utils/utils.R).
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

export NICU_DATA="${NICU_DATA:-applications/nicu/data/pa_data_overall.csv}"
export NICU_NSUB=0          # 0 = full data; e.g. 5000 for a test run
export NICU_CHUNK=4000      # test rows per mu-prediction chunk (memory knob)
export NICU_ABLOCK=2000     # a.out columns held at once by smooth_est (memory knob)
export NICU_SEED=234343

# R/4.4, NOT R/4.2: the 4.2 build links libreadline.so.6, absent on compute nodes.
module load R/4.4

# 4 elements = 2 epsilon values x {numerator, denominator}, at h = NICU_H_LP.
# -n 16 here (not 8): dctseff parallelises its influence-function loop over the
# 100 evaluation points with a FORK cluster sized to LSB_DJOB_NUMPROC.
# This stage does not read the CV output: the local-polynomial bandwidth is fixed
# at NICU_H_LP in common.R.  The CV stage is optional supporting analysis.
export NICU_METHOD=lp
Rscript applications/nicu/estimation/nicu-est.R

