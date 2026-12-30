#!/usr/bin/env bash
# Research-only exact static source recovery. Run from selected cloud workspace.
# Does not modify public main, publish a site, use the user's Mac, or remove recovery data.
set -euo pipefail
ROOT=$PWD
mkdir -p work0700/results work0730/results work0800/results work0830/results work0900/results
if [ ! -d work0700/repo/.git ]; then
 git clone --depth 1 --single-branch --branch redesign/v077-muscle --filter=blob:none --no-checkout https://github.com/szkawaharu/upper-limb-anatomy-lab.git work0700/repo
fi
cd work0700/repo
git rev-parse HEAD
git sparse-checkout init --no-cone
# Use the repository tree itself to enumerate exact root engine/old source pieces.
{
 printf '%s\n' /index.html /engine/ /anatomy/ /research/native-field-prep-repo0200.py /research/prefetch-full-atlas-git-0300-v077.mjs /research/mesh-pack-0830-v077.js /research/native-lat-webgl1-hook-0230.js /research/pec_three_exact_contact1230.py /research/four90-pair0330.py /research/fixed_contact0530.py /research/20261229-2330/ /research/20261230-0000/ /research/20261230-0030/ /research/20261230-0100/ /research/20261230-0130/ /research/20261230-0200/ /research/20261230-0230/ /research/20261230-0330/ /research/20261230-0400/divfree100-cumulative-0.35-0400.npz /research/20261230-0500/ /research/20261230-0530/stock-90-source-manifest0530.json /research/20261230-0530/stock-seven-source-manifest0530.json /research/20261230-0600/ /research/20261230-0630/ /research/20261230-0700/ /research/20261230-0730/ /research/20261230-0800/ /research/20261230-0830/ /research/20261230-0900/ /research/20261230-0930/ /research/20261230-1000/ /research/20261230-1030/ /research/20261230-1100/
 git ls-tree -r --name-only HEAD | grep -E '^([^/]+\.(js|mjs|json)|research/v077-20261229-0100-(source-rest|trap90-absolute).*|research/v077-20261228-1730-actual-native55-payload-part.*\.json)$' | sed 's@^@/@'
} | git sparse-checkout set --no-cone --stdin
git checkout HEAD
python research/native-field-prep-repo0200.py /tmp/native-lat-field0200
python research/20261230-0630/lat-lower-native0630.py
python research/20261230-0500/decode_native_high0500.py /tmp/dual-trap0500 --all
python research/20261230-0500/decode_ramp_candidate0500.py /tmp/dual-trap0500/native-trap-p90-87-90-exact.npz /tmp/ramp-lattice0500.npz
python - <<'PY'
from pathlib import Path
import json,numpy as np
r=json.load(open('research/20261230-0630/rig-native85-87.json'))
json.dump({k:r[k] for k in ['86','87']},open('../results/rig-stock86-87.json','w'))
s=Path('research/20261230-0730/prep-guarded-triple0730.py').read_text()
exec(s[:s.index("out=Path")]);assert H(hi.tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
np.savez_compressed('../../work0730/results/trap87-corrected0730.npz',rest=p['rest']*.00555,faces=p['sourceFaces'],position=hi)
PY
ATLAS_CACHE=/tmp/atlas0530 node research/prefetch-full-atlas-git-0300-v077.mjs
node research/20261230-0700/stock-endpoints0700.cjs
cd "$ROOT"
python - <<'PY'
from pathlib import Path
import zipfile,io,hashlib
repo=Path('work0700/repo/research')
for group,stem,dest,sha in [
('0700','diagnostic-recovery0700.zip','work0700/results','831b8a78f9d54847e5eb2819e67cff1ab205d9faee4215fdd42396822f74ac77'),
('0730','final-self-recovery0730.zip','work0730/results','bd93bf828d5b41c33482b3363c53f1abc36afc41c334217594689756846c1337'),
('0800','source-coverage-recovery0800.zip','work0800/results','70f5f92e63a4557901a762e70443e0552efee2851d4c656512a81d5c2d5085a0'),
('0800','validated-local-coverage0800.zip','work0800/results','4e6d66ebef5d508259ed659dd3058634009ea0ff4c14d5d87bd5e3dbb8340ece'),
('0830','ambient-recovery0830.zip','work0830/results','6b1252c35ccde05171626a3c6315dba251f7a1f4cccffb70e6cae4c80afe0b10'),
('0830','directional-guard2-actual-recovery0830.zip','work0830/results','d83041c7fee3968e0840ab139ba4e1e4f16ab2ce6efb467335a8ad148f8b2d6b'),
('0900','material-proof-recovery0900.zip','work0900/results','06cd467b84e13de985319d67edcb17568bd3483ab840b6a005163b6550c73663'),
('0900','material-next-recovery0900.zip','work0900/results','93c3a7fc111ff2be5d82789441d14e828ddde5e562c9460c0d0c64af8ab8d58e')]:
 p=repo/f'20261230-{group}';b=b''.join(f.read_bytes()for f in sorted(p.glob(stem+'.part*')));assert hashlib.sha256(b).hexdigest()==sha,(stem,len(b));z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;z.extractall(dest);print('exact archive',stem,len(b),len(z.namelist()))
PY
for d in 0700 0730 0800 0830 0900; do cp work0700/repo/research/20261230-$d/*.py work$d/results/; done
cp work0700/repo/research/20261230-0800/raster0800.cpp work0800/results/
g++ -O3 -shared -fPIC work0800/results/raster0800.cpp -o work0800/results/raster0800.so
cp work0700/repo/research/20261230-0900/material-safe-combined2-0900.npz work0900/results/
cat work0700/repo/research/20261230-0900/material-visual-candidate0900.npz.part* > work0900/results/material-admm-7-free-0.0015-0-1280900.npz
echo 'b04d11f126fb9f5d3739e9c2d5ba3945bed57317850c801428ebb9f92348c659  work0900/results/material-admm-7-free-0.0015-0-1280900.npz' | sha256sum -c -
echo 'fbc87adedb0a19c16bc6e192b8b5227191ec05e22e276cc109efe80127f2fb8e  work0900/results/material-safe-combined2-0900.npz' | sha256sum -c -

cp work0700/repo/research/20261230-0900/material-pixel-guard-7-4-0900.npz work0900/results/
echo '0e18cfeef7cff2f91ca9eec65c9201f2c69ba983b712ba88f5e92c258d6735ba  work0900/results/material-pixel-guard-7-4-0900.npz' | sha256sum -c -
cd work0700/repo; OPENBLAS_NUM_THREADS=1 MASK_ONLY=1 python ../../work0900/results/raster-restore-with-masks0900.py
cd "$ROOT"
mkdir -p work0930/results /tmp/baseline0700
cp work0700/results/serratus-native-repaired-870700.npz /tmp/baseline0700/
for f in work0700/repo/research/20261230-0930/*; do
 [ -f "$f" ] || continue
 case "$f" in *.py|*.cpp|*.cjs|*.json|*.md|*.npz|*.js|*.mjs) cp "$f" work0930/results/;; esac
done
python - <<'PY'
from pathlib import Path
import zipfile,io,hashlib,json
p=Path('work0700/repo/research/20261230-0930');m=json.load(open(p/'joint-recovery0930.json'));b=b''.join((p/r['file']).read_bytes()for r in m['parts']);assert hashlib.sha256(b).hexdigest()==m['sha']=='43fa6ebb7859bc11c7d7ca6a49e62fa8c3f67dae2f671a3fa0e7fb76bd9ddebd';z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip()is None;z.extractall('work0930/results')
for r in m['members']:assert hashlib.sha256((Path('work0930/results')/r['file']).read_bytes()).hexdigest()==r['sha']
print('exact joint recovery')
PY
cd work0700/repo
python research/20261230-0630/decode_lower_source0630.py
python research/20261230-0930/prep-temporal-display0930.py
# To rebuild all exact shape knot arrays for further contact/temporal work:
# OPENBLAS_NUM_THREADS=1 python ../../work0930/results/guard-temporal-area-full0930.py

cd "$ROOT"
mkdir -p work1000/results work1030/results
for d in 1000 1030; do
 for f in work0700/repo/research/20261230-$d/*; do
  [ -f "$f" ] || continue
  case "$f" in *.py|*.cpp|*.cjs|*.json|*.md|*.npz|*.js|*.mjs|*.jpg|*.gz) cp "$f" work$d/results/;; esac
 done
done
python - <<'PY2'
from pathlib import Path
import zipfile,io,hashlib,json
repo=Path('work0700/repo/research')
for group,stem,dest,sha in [
('1000','variant-recovery1000.zip','work1000/results','2ef02db357d236eb25c7b87b79cc5e2f413a80404d1beef4f53b6386705b764a'),
('1030','compare-recovery1030.zip','work1030/results','64611a1b454241bd109c7326cd3cefbadb0172fa92c3ab97a108177725eb0018'),
('1030','compare-recovery-next1030.zip','work1030/results','12f323265464b5532f25939ffb2a9e77d334ba40c77fac41fd6fecd87c0d5153')]:
 p=repo/f'20261230-{group}';b=b''.join(f.read_bytes()for f in sorted(p.glob(stem+'.part*')));assert hashlib.sha256(b).hexdigest()==sha,(stem,len(b));z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;z.extractall(dest);print('exact archive',stem,len(b),len(z.namelist()))
p=repo/'20261230-1030';manifest=json.load(open(p/'recovery-final1030.json'));parts=[p/x['file']for x in manifest['parts']];b=b''.join(x.read_bytes()for x in parts);assert hashlib.sha256(b).hexdigest()==manifest['sha'];z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;z.extractall('work1030/results')
for x in manifest['members']:assert hashlib.sha256((Path('work1030/results')/x['file']).read_bytes()).hexdigest()==x['sha']
PY2
cp work1000/results/sliding-combined-first1000.npz work1030/results/
g++ -O3 -shared -fPIC work1030/results/halfspace-project1030.cpp -o work1030/results/halfspace-project1030.so
# Grid array hashes are recorded separately; the grid files need not be
# archived as they can be recomputed from exact verified original STL.
cd work0700/repo
OPENBLAS_NUM_THREADS=1 python ../../work1030/results/sliding-bone-grid1030.py scapula 1.5
OPENBLAS_NUM_THREADS=1 python ../../work1030/results/sliding-bone-grid1030.py humerus 1.5
cd "$ROOT"
python - <<'PY2'
from pathlib import Path
import hashlib,json,numpy as np
p=Path('work1030/results');m=json.load(open(p/'grid-array-receipt1030.json'))
for f,r in m.items():
 q=np.load(p/f)
 for k,a in r['arrays'].items():
  assert hashlib.sha256(q[k].tobytes()).hexdigest()==a['sha'],(f,k)
print('Exact regenerated grid array verification')
PY2

cd "$ROOT"
mkdir -p work1100/results
for f in work0700/repo/research/20261230-1100/*; do
 [ -f "$f" ] || continue
 case "$f" in *.py|*.cpp|*.cjs|*.json|*.md|*.npz|*.js|*.mjs|*.jpg|*.gz) cp "$f" work1100/results/;; esac
done
python - <<'PY2'
from pathlib import Path
import zipfile,io,hashlib,json,numpy as np
p=Path('work0700/repo/research/20261230-1100');o=Path('work1100/results');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];raw=(P/a['file']).read_bytes();assert H(raw)==a['sha256'];source=np.frombuffer(raw,a['dtype']).reshape(a['shape']).view('<u4');U={'source':source}
for manifest in ['neutral-display-candidates1100.json','neutral-final-recovery1100.json']:
 q=json.load(open(p/manifest));assert q['sourceSHA']==a['sha256'];bs=[]
 for r in q['parts']:
  b=(p/r['file']).read_bytes();assert H(b)==r['sha'];bs.append(b)
 b=b''.join(bs);assert H(b)==q['archiveSHA'];arc=zipfile.ZipFile(io.BytesIO(b));assert arc.testzip() is None;arc.extractall(o)
 for r in q.get('members',[]):assert H((o/r['file']).read_bytes())==r['sha']
 for r in q['rows']:
  b=(o/r['file']).read_bytes();assert H(b)==r['deltaSHA'];z=np.load(io.BytesIO(b));v=U[r['reference']].copy();v[z['index']]^=z['xor'];assert H(v.tobytes())==r['positionSHA'];U[r['mode']]=v
  fn=r.get('rawFile') or {'fixed-shape':'low-fixed-local-256-01100.f32','fixed-transport':'low-humerus-all-fixed-30-1100.f32','fixed-joint32':'low-humerus-joint-fixed-321100.f32','slide-joint32':'low-humerus-joint-slide-321100.f32'}[r['mode']];(o/fn).write_bytes(v.tobytes())
 print('exact recovery',manifest,len(q['rows']))
PY2
cd work0700/repo
# Regenerate original stock pose source binding for low angles separately.
ATLAS_CACHE=/tmp/atlas0530 node ../../work1100/results/stock-low-endpoints1100.cjs
cd "$ROOT"
python - <<'PY2'
import json
r=json.load(open('/tmp/stock-native1100/receipt.json'));a=json.load(open('work1100/results/stock-low-receipt1100.json'));assert r==a;print('exact original stock low rig receipt')
PY2
