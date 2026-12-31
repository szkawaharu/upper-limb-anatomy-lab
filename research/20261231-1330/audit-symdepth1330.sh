#!/usr/bin/env bash
set -euo pipefail
m=$1
k=symdepth-native-serratus-$m-h12
L=../grid1200 S=../grid1300
# This script only audits files actually produced; no missing result claim.
for f in "$L/$k-lat.npz" "$S/$k-serratus.npz"; do test -s "$f"; done
python research/20261231-1000/exact-grid-occupied1000.py "$L/$k-lat.npz"
python research/20261231-1200/exact-common-monotone1200.py "$L/$k-lat.npz"
python research/20261231-1300/exact-serratus-canonical-material1300.py "$S/$k-serratus.npz"
python research/20261231-1200/exact-common-monotone1200.py "$S/$k-serratus.npz"
python research/20261231-1230/fast-common-evaluate1230.py "$m" "$k-lat"
python research/20261231-1300/fast-serratus-canonical1300.py serratus "$k-serratus"
python research/20261231-1200/common-self-audit1200.py "$L/$k-lat-part" "$m"
python research/20261231-1330/contact-and-bone1330.py "$m" mixed
python research/20261231-1330/contact-and-bone1330.py "$m" stock
python research/20261231-1330/contact-and-bone1330.py "$m" bone
