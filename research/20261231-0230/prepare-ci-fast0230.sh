#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research;S=$R/20261230-2130/restore-evidence2130.py;ROOT=work0000renderfast/recover
bash "$R/20261231-0030/prepare-source-fast0030.sh"
python "$S" "$R/20261231-0000" cycle0000 "$ROOT"
python "$ROOT/work0000archive/restore-aliases0000.py" "$ROOT"
python "$ROOT/work0000archive/xor-field0000.py" restore "$ROOT/work0000archive/xor-fields0000.zip" "$ROOT"
python "$S" "$R/20261231-0200" cycle0200 .
python work0200archive/restore-aliases0200.py .
python work0200archive/xor-field0200.py restore work0200archive/xor-fields0200.zip .
# Use the independently sourced exact chart for efficient CI reconstruction.
# Each byte identity must match the accepted endpoint receipt.
python - <<'PY'
from pathlib import Path
import json,subprocess,os
from concurrent.futures import ThreadPoolExecutor
R=Path('work0700/repo/research/20261231-0230');q=json.load(open(R/'expected-fast0230.json'));D=Path('work1730adaptexact')
def f(x):
 a=f'{x["angle"]:.12g}';m=x['mode'];p=D/f'pose-{a}';cmd=['python','work0200harm/independent-eval0200.py',x['fieldDir'],x['fieldTag'],m,a,x['deltaFile'],str(p)]
 subprocess.run(cmd,check=True)
 r=json.load(open(p/f'{m}-split.json'));assert all(r[k]==x[k]for k in ['gridSHA','sourceSHA','facesSHA','highSHA','lowSHA','decodedSHA','evalSHA'])
with ThreadPoolExecutor(max_workers=4)as ex:list(ex.map(f,q['rows']))
PY
python "$R/20261231-0230/prepare-display-fast0230.py"
