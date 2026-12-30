#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
A=work2030advance
x=$1
m=$2
D=work2030a${x/./_}
test -s "$A/bridge-$x-$m-neighbors.json"
# zero residual is a real sampled stock pass, but still undergoes full independent final audits.
count=$(python -c 'import json,sys;z=json.load(open(sys.argv[1]))["summary"];assert z["unresolved"]==0;print(z["newOrIncreasedChildWitnesses"])' "$A/bridge-$x-$m-neighbors.json")
echo "residual child count $count"
if [ "$count" = 0 ];then
 python - "$D" "$m" <<'PY'
import numpy as np,sys
from pathlib import Path
np.savez_compressed(Path(sys.argv[1])/f'vertex-delta-{sys.argv[2]}.npz',indices=np.empty(0,dtype=int),deltaMm=np.empty((0,3)))
PY
else
 python "$A/prep-axis1930.py" "$m" "$x" bridge "$D"
 python "$A/solve-axis-wide2000.py" "$x" "$m" bridge "$D"
 if ! test -s "$D/vertex-delta-$m.npz";then
  python "$A/vertex-disjunctive2000.py" "$m" "$x" "$D" "$D"
 fi
fi
test -s "$D/vertex-delta-$m.npz"
python "$A/patch-prism-high1930.py" "$D" "$A" "$x" "$m" 2/5
python "$A/material-component2000.py" "$A" bridge "$x" "$m" "$D"
