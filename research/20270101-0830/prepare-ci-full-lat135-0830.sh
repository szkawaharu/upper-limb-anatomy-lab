#!/bin/bash
set -euo pipefail
cd work1000/repo
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-0800
mkdir -p ../grid0700
python research/20270101-0700/restore-lat-pin-pack0700.py
python research/20270101-0730/lat135-scaffold-recovery0730.py restore component135-refcut0730-g0-fixed-h6-p111-r0.5-m0.01
cp ../grid0700/component135-refcut0730-g0-fixed-h6-p111-r0.5-m0.01-scaffold.npz ../grid0700/g0-refcut-seed0800.npz
cp ../grid0700/component135-refcut0730-g0-fixed-h6-p111-r0.5-m0.01-scaffold.json ../grid0700/g0-refcut-seed0800.json
python "$R/active-scaffold-recovery0800.py" restore lat135-g0-nested-mask0800
python "$R/lat135-g0-active-scaffold-to-field0800.py" lat135-g0-nested-mask0800 lat135-g0-nested-mask0800
# exact full candidate file identity verified by restore above; prior exact certificate tied to field
cp "$R"/lat135-g0-nested-mask0800-exact-{material,local-monotone,retained-injectivity}.json ../grid0700/
g++ -O3 -std=c++17 "$R/exact-source-cut0800.cpp" -lgmpxx -lgmp -o ../grid0700/exact-source-cut0800
g++ -O3 -std=c++17 -fno-fast-math "$R/exact-source-map0800.cpp" -lgmpxx -lgmp -o ../grid0700/exact-source-map0800
python "$R/prepare-h3-source-lattice0800.py" lat135-g0-nested-mask0800
python "$R/prepare-explicit-source-pack0800.py" ../grid0700/lat135-g0-h3-source-lattice0800.npz
D=../grid0700/component-source-g0-1-2-3-4-5-6-h3.0-5f8500109f96
mkdir -p ../grid0700/g0-h3-cpp-part0800
../grid0700/exact-source-cut0800 "$D/original/sourceFloat32.bin" "$D/original/faces.bin" 69938 139860 -27 -153 -3 3 69 139 33 ../grid0700/g0-h3-cpp-part0800/cut >../grid0700/g0-h3-cpp-part0800/cut.log
python "$R/assemble-cpp-source-partition0800.py" "$D" ../grid0700/g0-h3-cpp-part0800/cut ../grid0700/g0-h3-cpp-part0800/cut.log
python "$R/map-source-proof0800.py" ../grid0700/lat135-g0-nested-mask0800.npz ../grid0700/g0-h3-cpp-part0800/cut
T=joined78-135-checkpoint-slide-h6-p110-r0.5-m0.01
python research/20270101-0730/compact-lat135-field0730.py restore "$T"
cp research/20270101-0730/"$T".json research/20270101-0730/"$T"-exact-{material,monotone}.json ../grid0700/
QA_PARTITION_WORKERS=4 python research/20270101-0730/lat135-partition0730.py 7 "../grid0700/$T.npz"
python research/20270101-0730/lat135-evaluate0730.py 7 "../grid0700/$T.npz"
python "$R/prepare-full-lat135-diagnostic0800.py" ../grid0700/lat135-g0-nested-mask0800-part "../grid0700/$T-part" ../grid0700/full-lat135-diagnostic0830
cmp ../grid0700/full-lat135-diagnostic0830/manifest.json research/20270101-0830/full-lat135-payload-manifest0830.json
