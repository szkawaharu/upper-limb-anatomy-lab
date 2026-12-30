#!/bin/bash
set -euo pipefail
R=work0700/repo/research; mkdir -p work2230recover/initial work2330rig
python "$R/20261230-2130/restore-evidence2130.py" "$R/20261230-2200" initial2200 work2230recover/initial
cp "$R/20261230-2330/rig-merged2330.json" "$R/20261230-2330/stock-next2330.cjs" work2330rig/
(cd work0700/repo; ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs; node ../../work2330rig/stock-next2330.cjs)
python "$R/20261231-0000/pack-stock-cache0000.py"
