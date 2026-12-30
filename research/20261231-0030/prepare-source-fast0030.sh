#!/bin/bash
set -euo pipefail
# Exact expiring cache only; fail closed on any mismatched ZIP digest, part,
# or source file. Original source recovery scripts remain durable fallback.
R=work0700/repo/research;mkdir -p stock-source-fast work2000render
python - <<'PY'
from pathlib import Path
import json,subprocess,hashlib,zipfile,os
P=Path('work0700/repo/research/20261230-2230/fast-source-proof2230.json');q=json.load(open(P));D=Path('stock-source-fast');H=lambda b:hashlib.sha256(b).hexdigest()
for a in q['artifacts']:
 p=D/(a['name']+'.zip');
 with p.open('wb')as f:subprocess.run(['gh','api',f'repos/{os.environ["GITHUB_REPOSITORY"]}/actions/artifacts/{a["id"]}/zip'],stdout=f,check=True)
 b=p.read_bytes();assert 'sha256:'+H(b)==a['digest']and len(b)==a['size']
 with zipfile.ZipFile(p)as z:assert z.testzip()is None and all(Path(n).name==n for n in z.namelist());z.extractall(D)
print('All source cache artifact bytes matched')
PY
python "$R/20261230-2230/restore-fast2230.py" stock-source-fast
cp "$R/20261230-2000/actual-hook-93752000.js" work2000render/
# Recover exact previous 1.25 samples without rendering the old anchors.
S=$R/20261230-2130/restore-evidence2130.py;ROOT=work0000renderfast/recover;mkdir -p "$ROOT"
python "$S" "$R/20261230-2230" fields2230 "$ROOT"
python "$S" "$R/20261230-2300" higher2300 "$ROOT"
python "$ROOT/work2300archive/sparse-field2300.py" restore "$ROOT/work2300archive/sparse-field2300.json" "$ROOT"
python "$S" "$R/20261230-2330" cycle2330 "$ROOT"
python "$ROOT/work2330archive/restore-aliases2330.py" "$ROOT"
python "$ROOT/work2330archive/xor-field2330.py" restore "$ROOT/work2330archive/xor-fields2330.zip" "$ROOT"
