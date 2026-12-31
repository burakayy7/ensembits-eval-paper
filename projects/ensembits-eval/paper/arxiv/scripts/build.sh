#!/bin/zsh
# Regenerate every table and figure from the stored results, then build the whole paper. Run from anywhere.
set -eu
cd "$(dirname "$0")/.."          # paper/arxiv
root="$(cd ../.. && pwd)"; venv="$root/../../.venvs/ensembits-eval/bin/python"
[ -x "$venv" ] || venv="$root/.venvs/ensembits-eval/bin/python"
"$venv" -I scripts/gen_all.py
mkdir -p build/main && tectonic -X compile --keep-logs --keep-intermediates --outdir build/main main.tex 2>&1 | tail -60
ls -la build/main/main.pdf
