#!/usr/bin/env bash
# BLAS / OpenMP thread limits for Daedalus module runs (WDL tasks and Apptainer wrappers).
#
# Pin each process to one BLAS/OpenMP thread so R future::multisession workers do not
# oversubscribe LSF cores (N workers × many BLAS threads >> cpu allocation).
#
# Sourced from WDL command blocks (post_cellranger_*.wdl) and daedalus-apptainer-rscript.sh.
# Manual LSF scripts can: source "${ROOT}/scripts/daedalus-module-runtime-env.sh" before
# singularity exec --cleanenv --env OPENBLAS_CORETYPE=Haswell ...
#
# Override before sourcing:
#   DAEDALUS_OPENBLAS_CORETYPE, DAEDALUS_OMP_NUM_THREADS, etc.

export OMP_NUM_THREADS="${DAEDALUS_OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${DAEDALUS_OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${DAEDALUS_MKL_NUM_THREADS:-1}"
export NUMEXPR_NUM_THREADS="${DAEDALUS_NUMEXPR_NUM_THREADS:-1}"
export OPENBLAS_CORETYPE="${DAEDALUS_OPENBLAS_CORETYPE:-Haswell}"