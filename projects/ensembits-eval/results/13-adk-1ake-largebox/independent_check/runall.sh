#!/bin/sh
set -e
PY=<REPO_ROOT>/.venvs/ensembits-eval/bin/python
cd <SCRATCH>
for r in 1AKE_r1 1AKE_r2 1AKE_r3 4AKE_r1 4AKE_r2 4AKE_r3; do
  echo "=== $r ==="
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 nice -n 19 "$PY" -I s03_traj.py "$r" 2>&1 | grep -v dcdplugin
done
echo "ALL DONE"
