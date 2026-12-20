#!/bin/sh
set -eu
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error "$(dirname "$0")/verify.py"
