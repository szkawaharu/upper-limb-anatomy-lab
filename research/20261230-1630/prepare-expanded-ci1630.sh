#!/bin/bash
# Same source recovery path used on the cloud, no different atlas/geometry.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
mkdir -p work{1100,1230,1300,1330,1430}/results work1600 work1630
cp work0700/repo/research/20261230-1600/{actual-field-split1600.py,actual-harmonic1600.py,actual-corrected-grid1600.py,actual-split-hook1600.js,actual-split1600.mjs,interior-rig-bones1600.json,prepare-ci-display1600.py} work1600/
ln -s "$PWD/work1230/phase-artifact" work1230/phase
cd work0700/repo
python - <<'PY'
from pathlib import Path
import hashlib,json,zipfile,io
base=Path('../..')
for cycle in ('1100','1230','1300','1330','1430'):
 p=Path('research/20261230-'+cycle);d=base/('work'+cycle)/'results'
 for f in p.iterdir():
  if f.suffix in ['.py','.json','.npz','.gz','.cjs','.cpp']: (d/f.name).write_bytes(f.read_bytes())
 if (p/f'research-recipes{cycle}.json').exists():
  r=json.loads((p/f'research-recipes{cycle}.json').read_text()); b=b''.join((p/q['file']).read_bytes() for q in r['parts']); assert hashlib.sha256(b).hexdigest()==r['archiveSHA'];zipfile.ZipFile(io.BytesIO(b)).extractall(d)
p=Path('research/20261230-1130');r=json.load(open(p/'axis-recovery-final1130.json'));b=b''.join((p/q['file']).read_bytes()for q in r['parts']);assert hashlib.sha256(b).hexdigest()==r['sha256'];z=zipfile.ZipFile(io.BytesIO(b));q=next(x for x in r['members']if x['file']=='neutral-humerus-distance-fixed1100.npz');v=z.read(q['file']);assert hashlib.sha256(v).hexdigest()==q['sha256'];(base/'work1100/results'/q['file']).write_bytes(v)
PY
python research/native-field-prep-repo0200.py /tmp/native-lat-field0200
python research/20261230-1430/prep-dense-sequence1430.py
cd ../..
python work1430/results/restore-maps1430.py
python work1430/results/restore-partition1430.py
mkdir -p work1230/rounded
for f in common-source-partition1200-exact.json.gz common-source-partition1200.json compact-common-partition1200.npz compact-common-partition1200.json conforming-common-fixed1200-diagnostic.npz conforming-common-slide1200-diagnostic.npz;do ln -s ../phase/$f work1230/rounded/$f;done
for m in fixed slide;do cp /tmp/protected-display1230/0-rounded-$m-lat.f32 work1230/rounded/compact-common-${m}1200.f32;done
cd work0700/repo
python ../../work1300/results/contact-conforming-mesh1300.py
cd ../..
ln -s contact work1300/low025corrected
cd work0700/repo
python ../../work1300/results/local-trap-partition1300.py
cd ../..
cp work1300/results/local-trap-partition1300.json work1300/results/local-trap-partition1300-original.json
python work1430/results/restore-final-source1430.py
cp work1330/results/near-protect-fixed1330.npz work1330/results/near-protect-slide1330.npz
cp work0700/repo/research/20261230-1630/{expanded-local-partition1630.py,assemble-expanded-source1630.py,eval-expanded-split1630.py,actual-expanded-hook1630.js,actual-expanded1630.mjs,prepare-expanded-display1630.py,restore-ci-fields1630.py} work1630/
python work1630/restore-ci-fields1630.py
cd work0700/repo
python ../../work1630/expanded-local-partition1630.py
cd ../..
python work1630/assemble-expanded-source1630.py
for a in .25 .5;do for m in fixed slide;do python work1630/eval-expanded-split1630.py "$a" "$m" &done;wait;done
python work1630/prepare-expanded-display1630.py
