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
mkdir -p work1730adaptexact work1730render075
cp work0700/repo/research/20261230-1730/{eval-render0751730.py,prepare-display0751730.py,actual0751730.mjs,actual-hook0751730.js,restore-source-patch1730.py,restore-selected1730.py} work1730render075/
(cd work0700/repo;python ../../work1630plus/expanded-local-partition1630plus.py)
python work1630plus/assemble-expanded-source1630plus.py
python work1730render075/restore-source-patch1730.py work0700/repo/research/20261230-1730 work1730adaptexact/expanded-source
python work1730render075/restore-selected1730.py work0700/repo/research/20261230-1730
for m in fixed slide;do python work1730render075/eval-render0751730.py .75 "$m" &done;wait
python work1730render075/prepare-display0751730.py
