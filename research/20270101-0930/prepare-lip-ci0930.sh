#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# Start from repo root; no stock/neighbor material replay required to reproduce the exact already-checked display.
D=../grid1400;G=../grid0100;R=research/20270101-0930;R0=research/20270101-0100
mkdir -p "$D/trap" "$G" ../grid1800 ../grid0930/d3
gh api "repos/${GITHUB_REPOSITORY}/actions/artifacts/18362178070/zip" > ../grid0930/d3.zip
echo '2ffe809eab4925cebcc1a14cce803e33698252eae5656db1eb8a803663682734  ../grid0930/d3.zip' | sha256sum -c -
unzip -q ../grid0930/d3.zip -d ../grid0930/d3
cmp ../grid0930/d3/manifest.json research/20270101-0630/middle-crease-d3-payload-manifest0630.json
python research/20261231-0230/restore-trap-compare0230.py research/20261231-0230 "$D/trap"
python research/20261231-1400/partition-trap1400.py 24 001 4
cp research/20261231-1800/upper135-local-h6-transfer1800.npz ../grid1800/upper132-local-h6-1800.npz
python research/20261231-1800/upper132-local-source1800.py
python research/20261231-1400/compact-trap-ambient1400.py unpack
cp research/20261231-1400/trap-ambient-h24-p001-w0-boneguard-neighbor-exact-{material,monotone}.json "$D/"
cp research/20261231-1800/upper135-local-h6-transfer1800.npz "$G/"
cp "$R0/upper-contact-h3-base0100.npz" "$G/"
python "$R0/upper-contact-h3-source0100.py"
python "$R0/upper-contact-h6-rational0100.py" upper135-local-h6-transfer1800
cp research/20270101-0130/upper-contact-h3-bidirectional-b0130.npz "$G/"
python "$R0/upper-contact-h3-rational0100.py" upper-contact-h3-bidirectional-b0130
python "$R0/local-h2-exact-material0100.py" upper-contact-h3-bidirectional-b0130
python "$R0/local-h2-exact-mono0100.py" upper-contact-h3-bidirectional-b0130
python "$R/upper-lip-patch-base0930.py"
python "$R/upper-lip-h6-source0930.py"
for tag in upper-lip-h6-base0930 upper-lip-h6-050-0930 upper-lip-h6-100-0930;do
 if [[ "$tag" != upper-lip-h6-base0930 ]];then cp "$R/$tag.npz" "$G/";fi
 python "$R/upper-lip-h6-rational0930.py" "$tag"
 python "$R0/local-h2-exact-material0100.py" "$tag"
 python "$R0/local-h2-exact-mono0100.py" "$tag"
 python "$R/upper-lip-h6-evaluate0930.py" "$tag"
done
python "$R/prepare-lip-payload0930.py"
