#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261230-2230
# Rebuild exact last qualified source using established recipe, skip display evaluation and re-render.
sed '/for m in fixed slide;do python work1730render075\/eval-render0751730.py/,$d' work0700/repo/research/20261230-1730/prepare-ci0751730.sh > work2230-fast-source-only.sh
bash work2230-fast-source-only.sh
mkdir -p work2230recover/fields/work2200next work2000advance work2230fast
cp work0700/repo/research/20261230-2130/low-grid-owner-{fixed,slide}1300.npz work1300/results/
# Grid definitions for independent exact chart from already archived qualified field.
python work0700/repo/research/20261230-2130/restore-evidence2130.py work0700/repo/research/20261230-2200 fields2200 work2230recover/fields
ln -s "$(realpath work1730adaptexact/expanded-source)" work2000advance/expanded-source
python "$R/rebuild-chart2230.py"
python "$R/fast-source-pack2230.py"
