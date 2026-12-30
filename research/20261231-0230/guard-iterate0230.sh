set -euo pipefail
cd /workspace/scratch/b4651699ace7
for n in 1 2 3 4 5 6; do
 mkdir -p work0230trap/guard-history/$n
 cp work0230trap/regularize-guard0230.json work0230trap/guard-history/$n/
 for a in 30 60; do cp work0230trap/contacts-regularize-guard-$a/receipt.json work0230trap/guard-history/$n/contact-$a.json; done
 OPENBLAS_NUM_THREADS=1 python work0230trap/regularize-guard0230.py continue
 for a in 30 60;do OPENBLAS_NUM_THREADS=1 python work0230trap/contact-local-trap0230.py $a regularize-guard >work0230trap/contact-regularize-guard-$a.log 2>&1 & done;wait
 nnew=$(python - <<'PY'
import json
add=rem=0
for a in (30,60):
 s=json.load(open(f'work0230trap/contacts-stock-{a}/receipt.json'));c=json.load(open(f'work0230trap/contacts-regularize-guard-{a}/receipt.json'));assert c['all16']
 for sr,cr in zip(s['rows'],c['rows']):
  A={tuple(x[:2])for x in sr['newWitnesses']};B={tuple(x[:2])for x in cr['newWitnesses']};add+=len(B-A);rem+=len(A-B)
print(add)
PY
)
 echo NEW_PAIR_IDS $nnew
 if [ "$nnew" = 0 ]; then break; fi
done
