#!/bin/bash
set -euo pipefail
tag=${1%%:*};a=${1##*:};G=../grid0030
python research/20261231-1000/exact-grid-material1000.py ../grid1400/$tag.npz > "$G/$tag-material.log" 2>&1
python research/20261231-1200/exact-common-monotone1200.py ../grid1400/$tag.npz > "$G/$tag-mono.log" 2>&1
python research/20270101-0030/evaluate-sample0030.py "$tag" "$a" > "$G/$tag-decode.log" 2>&1
