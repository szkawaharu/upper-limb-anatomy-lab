#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-1000
G=../grid0100
mkdir -p ../grid1000/sparse-payload "$G/upper-lip-h6-base0930-source0930" "$G/upper-contact-h3-base0100-source0100" ../grid1000/prior-payload
fetch() { gh api "repos/${GITHUB_REPOSITORY}/actions/artifacts/$1/zip" > "../grid1000/$1.zip"; echo "$2  ../grid1000/$1.zip" | sha256sum -c -; unzip -q "../grid1000/$1.zip" -d "$3"; }
fetch 18372340652 58cb6345138c62e80adefc739a4b235aa87f1cf1f058656fb8092be4817435c8 ../grid1000/sparse-payload
fetch 18371395881 702ce7ac1b66e54129f659a80dc9836aa5c7c5eb40628ba72a2296713a87794b "$G/upper-lip-h6-base0930-source0930"
fetch 18370603696 733abcaaa26f46b79c7ee449a321c1083eb63f1730a92243ca92d4bdcf650fad ../grid1000/prior-payload
cmp ../grid1000/sparse-payload/manifest.json "$R/sparse-payload-manifest1000.json"
cmp ../grid1000/prior-payload/manifest.json research/20270101-0930/lip-payload-manifest0930.json
python - <<'PY'
from pathlib import Path
import numpy as np,hashlib,json
H=lambda b:hashlib.sha256(b).hexdigest()
G=Path('../grid0100');p=G/'upper-lip-h6-base0930-source0930';o=G/'upper-contact-h3-base0100-source0100';a=np.load(p/'source.npz')
r=json.load(open('research/20270101-0930/lip-source-partition0930.json'));q=json.load(open('research/20270101-0100/upper-contact-h3-base0100-source-receipt.json'))
assert H((p/'source.npz').read_bytes())==r['arraySHA'] and H((p/'new-exact.json.gz').read_bytes())==r['coordsGzipSHA']
assert all(H(a[k].tobytes())==r[v]for k,v in [('sourceMm','sourceMmSHA'),('faces','facesSHA'),('priorHybridChildren','priorHybridChildrenSHA'),('parents','parentsSHA')])
U=a['sourceMm'][:q['hybridVertices']];F=np.fromfile('../grid1000/prior-payload/raw135-upper-faces.bin','<u4').reshape(-1,3)
assert H(U.tobytes())==q['sourceMmSHA']and H(F.tobytes())==q['facesSHA']
np.savez(o/'source.npz',sourceMm=U,faces=F)
print('verified old exact source points and face identity')
PY
python "$R/source-tessellation-normals1000.py"
python "$R/source-fastcoherent-normal1000.py"
python research/20270101-1030/prepare-fast-payload1030.py
