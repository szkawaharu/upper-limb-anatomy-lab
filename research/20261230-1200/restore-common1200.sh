#!/usr/bin/env bash
# Restore exact source and neutral common-grid research files only.
# Run from development cloud workspace. No public deployment or Mac access.
# Optional REBUILD_PARTITION=1 and REBUILD_ATLAS=1.
set -euo pipefail
ROOT=$PWD
mkdir -p work0700 work1100/results work1130/results work1200/results
if [ ! -d work0700/repo/.git ]; then
 git clone --depth 1 --single-branch --branch redesign/v077-muscle --filter=blob:none --no-checkout https://github.com/szkawaharu/upper-limb-anatomy-lab.git work0700/repo
fi
cd work0700/repo
git rev-parse HEAD
git sparse-checkout init --no-cone
{
 printf '%s\n' /index.html /engine/ /anatomy/ /research/native-field-prep-repo0200.py /research/prefetch-full-atlas-git-0300-v077.mjs /research/fixed_contact0530.py /research/20261229-2330/ /research/20261230-0000/ /research/20261230-0030/ /research/20261230-0100/ /research/20261230-0130/ /research/20261230-0200/ /research/20261230-0330/atlas-receipt0330.json /research/20261230-1100/ /research/20261230-1130/ /research/20261230-1200/
 git ls-tree -r --name-only HEAD | grep -E '^([^/]+\.(js|mjs|json)|research/v077-20261229-0100-(source-rest|trap90-absolute).*|research/v077-20261228-1730-actual-native55-payload-part.*\.json)$' | sed 's@^@/@'
} | git sparse-checkout set --no-cone --stdin
git checkout HEAD
python research/native-field-prep-repo0200.py /tmp/native-lat-field0200
if [ "${REBUILD_ATLAS:-0}" = 1 ]; then
 ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs
fi
cd "$ROOT"
for d in 1100 1130 1200; do
 for f in work0700/repo/research/20261230-$d/*; do
  case "$f" in *.py|*.json|*.md|*.mjs|*.sh|*.jpg|*.gz) cp "$f" work$d/results/;; esac
 done
done
python - <<'PY'
import pathlib,hashlib,numpy as np,zipfile,io,json
P=pathlib.Path('/tmp/native-lat-field0200');repo=pathlib.Path('work0700/repo/research');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];raw=(P/a['file']).read_bytes();assert H(raw)==a['sha256'];X=np.frombuffer(raw,a['dtype']).reshape(a['shape']);U=X.view('<u4')
p=repo/'20261230-1200';out=pathlib.Path('work1200/results');q=json.load(open(p/'common-map-recovery1200.json'));assert q['sourceSHA']==a['sha256'];parts=[]
for r in q['parts']:
 b=(p/r['file']).read_bytes();assert H(b)==r['sha256'];parts.append(b)
z=b''.join(parts);assert H(z)==q['archiveSHA'];arc=zipfile.ZipFile(io.BytesIO(z));assert arc.testzip() is None
for r in q['rows']:
 b=arc.read(r['file']);assert H(b)==r['sha256'];g=np.load(io.BytesIO(b));assert H(g['mapped'].tobytes())==r['mappedSHA'];V=U.copy();V[g['index']]^=g['xor'];v=V.view('<f4');assert H(v.tobytes())==r['positionSHA'];np.savez_compressed(out/(r['stem']+'.npz'),origin=g['origin'],step=g['step'],mapped=g['mapped'],sourceShape=g['sourceShape'],position=v,sourceSHA=g['sourceSHA']);(out/(r['stem']+'.f32')).write_bytes(v.tobytes());print('exact common map',r['mode'],r['mappedSHA'],r['positionSHA'])
# Recover exact previous neutral sparse arrays used as data targets.
p=repo/'20261230-1100';out=pathlib.Path('work1100/results');values={'source':U}
for manifest in ['neutral-display-candidates1100.json','neutral-final-recovery1100.json']:
 q=json.load(open(p/manifest));assert q['sourceSHA']==a['sha256'];parts=[]
 for r in q['parts']:
  b=(p/r['file']).read_bytes();assert H(b)==r['sha'];parts.append(b)
 z=b''.join(parts);assert H(z)==q['archiveSHA'];arc=zipfile.ZipFile(io.BytesIO(z));assert arc.testzip() is None;arc.extractall(out)
 for r in q.get('members',[]):assert H((out/r['file']).read_bytes())==r['sha']
 for r in q['rows']:
  b=(out/r['file']).read_bytes();assert H(b)==r['deltaSHA'];g=np.load(io.BytesIO(b));v=values[r['reference']].copy();v[g['index']]^=g['xor'];assert H(v.tobytes())==r['positionSHA'];values[r['mode']]=v
  fn=r.get('rawFile') or {'fixed-shape':'low-fixed-local-256-01100.f32','fixed-transport':'low-humerus-all-fixed-30-1100.f32','fixed-joint32':'low-humerus-joint-fixed-321100.f32','slide-joint32':'low-humerus-joint-slide-321100.f32'}[r['mode']];(out/fn).write_bytes(v.tobytes())
p=repo/'20261230-1130';q=json.load(open(p/'axis-recovery-final1130.json'));parts=[]
for r in q['parts']:
 b=(p/r['file']).read_bytes();assert H(b)==r['sha256'];parts.append(b)
z=b''.join(parts);assert H(z)==q['sha256'];arc=zipfile.ZipFile(io.BytesIO(z));assert arc.testzip() is None;dest=pathlib.Path('work1130/results');arc.extractall(dest)
for r in q['members']:assert H((dest/r['file']).read_bytes())==r['sha256']
(out/'neutral-humerus-distance-fixed1100.npz').write_bytes((dest/'neutral-humerus-distance-fixed1100.npz').read_bytes())
PY
cd work0700/repo
if [ "${REBUILD_PARTITION:-0}" = 1 ]; then
 OPENBLAS_NUM_THREADS=1 python ../../work1200/results/common-source-partition-v2-1200.py constrained-witness-fixed-8-0.2-300-0.49-0.171200.npz
fi
