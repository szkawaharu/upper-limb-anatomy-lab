#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0130; R0=research/20270101-0100; G=../grid0100; D=../grid1400
mkdir -p ../grid0130 "$G" "$D"
bash "$R0/restore-trap0100.sh"
python "$R0/build-actual-neighbors0100.py"
mid=middle-trap-localh2-depth-edges0100; mb=middle-trap-localh2-base0100
cp "$R0/$mb.npz" "$R0/$mb.json" "$R0/$mid.npz" "$G/"
cp "$R0/$mb.json" "$G/$mid.json"
python "$R0/local-h2-source0100.py"
python "$R0/local-h2-exact-field0100.py" "$mid"
python "$R0/local-h2-exact-material0100.py" "$mid"
python "$R0/local-h2-exact-mono0100.py" "$mid"
python "$R0/local-h2-evaluate0100.py" "$mid"
python research/20261231-1400/compact-trap-ambient1400.py unpack
cp research/20261231-1400/trap-ambient-h24-p001-w0-boneguard-neighbor-exact-{material,monotone}.json "$D/"
cp research/20261231-1800/upper135-local-h6-transfer1800.npz "$G/"
cp "$R0/upper-contact-h3-base0100.npz" "$G/"
python "$R0/upper-contact-h3-source0100.py"
python "$R0/upper-contact-h6-rational0100.py" upper135-local-h6-transfer1800
up=upper-contact-h3-bidirectional-a0130
cp "$R/$up.npz" "$G/"
python "$R0/upper-contact-h3-rational0100.py" "$up"
python "$R0/local-h2-exact-material0100.py" "$up"
python "$R0/local-h2-exact-mono0100.py" "$up"
python "$R0/upper-contact-h3-evaluate0100.py" "$up"
python "$R/prepare-bidirectional-payload0130.py"
