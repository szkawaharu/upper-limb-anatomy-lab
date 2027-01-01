#!/bin/bash
set -euo pipefail
cd work1000/repo
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0900
mkdir -p ../grid0900/lat
# Earlier measured135 LAT payload has an independently verified immutable digest.
if gh api "repos/${GITHUB_REPOSITORY}/actions/artifacts/18367323188/zip" > ../grid0900/lat.zip; then
  echo '8b5f3fd874e0e2c3d8d8d6c33e6e94f9329a6530aae9f5daa48287df5aa6c0a0  ../grid0900/lat.zip' | sha256sum -c -
  unzip -q ../grid0900/lat.zip -d ../grid0900/lat
  L=../grid0900/lat
else
  # Artifact expiration only: deterministic independently pinned rebuild.
  cd ../..
  bash work1000/repo/research/20270101-0830/prepare-ci-full-lat135-0830.sh
  cd work1000/repo
  L=../grid0700/full-lat135-diagnostic0830
fi
cmp "$L/manifest.json" research/20270101-0830/full-lat135-payload-manifest0830.json
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs > ../grid0900/atlas.log
bash "$R/prepare-serratus-source0900.sh"
python "$R/prepare-comparison-payload0900.py" "$L" ../grid0900/samebody
