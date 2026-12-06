#!/bin/sh
# Plain /bin/sh, NOT a login shell.  A login shell (bash -l) is refused on the
# PMACS compute nodes ("no direct access allowed").  `module` is already
# initialised for /bin/sh, so `module load` works without one.

### -- job name and array range --
#BSUB -J "nicu-cv-sm[1-32]"

### -- slots, all on one host --
#BSUB -n 8
#BSUB -R "span[hosts=1]"

### -- memory is enforced PER-JOB / PER-HOST (total across all workers) on this
### -- cluster, NOT per slot, despite the PMACS wiki wording.
#BSUB -R "rusage[mem=48GB]"
#BSUB -M 72GB

### -- email notifications (start + completion) --
#BSUB -u luke.keele@gmail.com
#BSUB -B
#BSUB -N

### -- NOTE: log/ must already exist at SUBMIT time -- LSF opens these files
### -- itself and will not create the directory.  Run once, before any bsub:
### --     mkdir -p results/applications/nicu/log results/applications/nicu/parts results/applications/nicu/routput
### -- output/error (%J = job id, %I = array index; written at job END, use bpeek) --
#BSUB -o results/applications/nicu/log/cv-sm-%J-%I.out
#BSUB -e results/applications/nicu/log/cv-sm-%J-%I.err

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

# 32 array elements = 2 epsilon values x {y, a} x NICU_HCHUNKS bandwidth CHUNKS.
#
# The grid is NOT one bandwidth per element any more.  cv() restores the RNG
# state at the top of every bandwidth iteration, so a multi-h call is
# identical to separate per-h calls.
# That makes the partition of the grid across elements a pure SCHEDULING knob
# with no effect on results, and lets the grid be widened without paying the
# three SuperLearner nuisance fits per bandwidth -- they are paid per chunk.
#
# NICU_HCHUNKS, not length(NICU_HS), sets the array range:
#   range = 2 (epsilon) x 2 (y, a) x NICU_HCHUNKS
# Keep NICU_HCHUNKS = 8 and the [1-32] above stays correct whatever grid you
# use.  Raise it (more, shorter elements) if wall clock per element is the
# binding constraint; lower it if the queue's slot cap is.
export NICU_HCHUNKS=8
export NICU_METHOD=smooth
Rscript applications/nicu/estimation/nicu-cv.R

