#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/20270101-1000;G=../grid0100;D=../grid1400
mkdir -p /tmp/atlas0530 "$D" "$G" ../grid1000/sparse-payload ../grid0930/d3
gh api "repos/${GITHUB_REPOSITORY}/actions/artifacts/18372340652/zip" > ../grid1000/sparse.zip
echo '58cb6345138c62e80adefc739a4b235aa87f1cf1f058656fb8092be4817435c8  ../grid1000/sparse.zip' | sha256sum -c -
unzip -q ../grid1000/sparse.zip -d ../grid1000/sparse-payload
gh api "repos/${GITHUB_REPOSITORY}/actions/artifacts/18362178070/zip" > ../grid0930/d3.zip
echo '2ffe809eab4925cebcc1a14cce803e33698252eae5656db1eb8a803663682734  ../grid0930/d3.zip' | sha256sum -c -
unzip -q ../grid0930/d3.zip -d ../grid0930/d3
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs
python - <<'PY'
import json,gzip,hashlib
from pathlib import Path
a=json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'));assert a['allPassed']and len(a['verified'])==156
for q in a['verified']:
 b=(Path('/tmp/atlas0530')/(q['id']+'.stl')).read_bytes()
 assert len(b)==q['bytes']and hashlib.sha256(b).hexdigest()==q['sha256']
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==q['gitBlobSha1']
Path('research/20261231-0330/atlas-receipt0330.json').write_text(json.dumps(a))
PY
node research/20270101-0300/stock-broad0300.cjs
ln -s /tmp/stock-broad0300 /tmp/stock-component1000
node research/20261231-1430/neighbor-raw1430.mjs
python research/20261231-1430/partition-middle-canonical1430.py 4 000 4
cp research/20270101-0100/middle-trap-localh2-base0100.npz "$G/"
python "$R/restore-middle-medial-source1000.py"
python "$R/middle-shoulder-h2-base1000.py"
python "$R/middle-shoulder-h2-source1000.py"
# Restore the medial field's identical H4 parent support. Its original parent
# file is reconstructed deterministically by a separate existing recovery.
cp research/20270101-0130/middle-shoulder-gap-b0130.npz "$D/"
cp research/20270101-0100/middle-trap-localh2-depth-edges0100.npz "$G/"
# B H4 preserves all medial support. Same exact integer field hash is verified.
cp research/20270101-0130/middle-shoulder-gap-b0130-hybrid.json "$G/middle-trap-localh2-depth-edges0100.json"
python research/20270101-0100/local-h2-exact-field0100.py middle-trap-localh2-depth-edges0100
for tag in middle-shoulder-h2-base1000 "$@"; do
 if [[ "$tag" != middle-shoulder-h2-base1000 ]]; then cp "$R/$tag.npz" "$G/"; cp "$R/middle-shoulder-h2-base1000.json" "$G/$tag.json"; python research/20270101-0100/local-h2-exact-field0100.py "$tag"; fi
 python research/20270101-0100/local-h2-exact-material0100.py "$tag"
 python research/20270101-0100/local-h2-exact-mono0100.py "$tag"
 python "$R/middle-shoulder-h2-evaluate1000.py" "$tag"
done
python "$R/prepare-middle-shoulder-payload1000.py" "$@"
