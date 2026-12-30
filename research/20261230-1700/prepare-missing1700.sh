#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
# First-stage recovery reproduces exact source; no authority to change source.
bash work0700/repo/research/20261230-1700/prepare-source-only1700.sh
# Restore the prior cycle's exact recipes and local field archives.
python - <<'PY'
from pathlib import Path
import json,hashlib,zipfile,io
P=Path('work0700/repo/research/20261230-1630');r=json.load(open(P/'final-recipes1630.json'));H=lambda b:hashlib.sha256(b).hexdigest();parts=[]
for q in r['parts']:
 b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==r['archiveSHA'];z=zipfile.ZipFile(io.BytesIO(b))
# Avoid overwriting first-stage source recovery with stale diagnostics.
for n in z.namelist():
 if n.startswith('work1630plus/'):z.extract(n)
PY
# First-stage restored .25 guard and .5 wide main fields; plus local grids
# have exact archived coefficients, including final .5 guard. No recalculation.
mkdir -p work1700
cp work0700/repo/research/20261230-1700/{eval1700.py,prepare-display1700.py,actual1700.mjs,actual-hook1700.js} work1700/
(cd work0700/repo;python ../../work1630plus/expanded-local-partition1630plus.py)
python work1630plus/assemble-expanded-source1630plus.py
ln -s ../work1630plus/expanded-source work1700/expanded-source
for m in fixed slide;do
 cp work1630/field-$m-0.25-main.npz work1700/field-$m-0.25-main.npz
 cp work1630/field-$m-0.5-main.npz work1700/field-$m-0.5-main.npz
 cp work1630plus/field-$m-0.25-local.npz work1700/field-$m-0.25-local.npz
 cp work1630plus/guard-field-$m-0.5-local.npz work1700/field-$m-0.5-local.npz
done
for a in .25 .5;do for m in fixed slide;do python work1700/eval1700.py "$a" "$m" &done;wait;done
python work1700/prepare-display1700.py
