#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for t in constants verify independent flight controls
do
    python3 -B "$t.py"
done
