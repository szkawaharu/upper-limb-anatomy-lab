#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
R=work0700/repo/research/20261231-0030; P=work0700/repo/research/20261230-2100; S=work0700/repo/research/20261230-2130;H=work0700/repo/research/20261231-0000
bash "$R/prepare-source-fast0030.sh"
ROOT=work0000renderfast/recover
python "$S/restore-evidence2130.py" "$H" cycle0000 "$ROOT"
python "$ROOT/work0000archive/restore-aliases0000.py" "$ROOT"
python "$ROOT/work0000archive/xor-field0000.py" restore "$ROOT/work0000archive/xor-fields0000.zip" "$ROOT"
python - <<'PY'
import json,shutil
from pathlib import Path
R=Path('work0700/repo/research/20261231-0030');q=json.load(open(R/'expected-fast0030.json'));D=Path('work1730adaptexact');ROOT=Path('work0000renderfast/recover')
for row in q['rows']:
 a=f'{row["angle"]:.12g}';m=row['mode'];s=ROOT/row['fieldDir'];tag=row['fieldTag'];o=Path('work0000renderfast')/f'delta-{a}';o.mkdir(exist_ok=True,parents=True)
 for k in ['main','local','fine']:
  n=f'fine-{m}-{a}.npz'if k=='fine'else f'field-{m}-{a}-{k}.npz';shutil.copyfile(s/(tag+'-'+n),D/('disjunctive-'+n))
 shutil.copyfile(ROOT/row['deltaFile'],o/f'vertex-delta-{m}.npz')
PY
pids=();for a in $(python -c 'import json;print(*sorted(set(json.load(open("work0700/repo/research/20261231-0030/expected-fast0030.json"))["sequence"])))');do for m in fixed slide;do python "$P/eval-render-tent2100.py" "$a" "$m" "work0000renderfast/delta-$a" &pids+=("$!");done;done
for p in "${pids[@]}";do wait "$p";done
python "$R/prepare-display-fast0030.py"
