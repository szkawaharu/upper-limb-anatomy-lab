from pathlib import Path
import hashlib,json,zipfile
D=Path('work1900archive');H=lambda b:hashlib.sha256(b).hexdigest()
files=set()
def add(pattern):
 for p in Path('.').glob(pattern):
  if p.is_file() and not p.is_symlink():files.add(p)
for d in ['work1900vertexlow','work1830vertexmid','work1900vertexhigh']:
 for p in ['*.py','tent-*.json','tent-*-nonshared-witness.json.gz','tent-*-shared-witness.json.gz','ideal-*.json','vertex-delta-*.npz','independent-tent-*/*split.json','tent-pose-*/*split.json','tent-pose-*/*bone1200.json','tent-pose-*/compact-common-metrics1200.json']:add(f'{d}/{p}')
for p in ['disjunctive-field-*-reserve1830.json','disjunctive-reserve-*-0.*.json']:add('work1830small/'+p)
for p in ['*.py','interp-*.json','material-composed-linear1900.json','linear-contact-proof1900.json','linear-*/receipt.json','linear-*/dimension.json']:add('work1900interp/'+p)
for d in ['work1900advance','work1900hybrida','work1900hybridb','work1900axis','work1900higher','work1900directa','work1900directb','work1900generic']:
 for p in ['*.py','*neighbors.json','*solve*.json','minslack-*.json','*reserve*.json','*1_20.json','generic-tent-*.json','patch-prism-*.json','vertex-delta-*.npz','*pose-*/*split.json','tent-pose-*/*bone1200.json','tent-pose-*/compact-common-metrics1200.json','tent-*-contact.json','tent-*-nonshared-witness.json.gz','tent-*-shared-witness.json.gz','ideal-*.json']:add(f'{d}/{p}')
for p in ['work1900archive/verify-three1900.py','work1900archive/three-receipts1900.json','work1900render/verify-actual-near1900.py','work1900render/verify-normal-near1900.mjs']:add(p)
# Solver arrays/witness choices can be regenerated with archived scripts
# and exact coefficient artifacts. Keep all summary fields and hashes.
rows=[]
with zipfile.ZipFile(D/'evidence1900.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes();original=H(raw);trim=False
  if f.suffix=='.json' and len(raw)>350000:
   try:
    j=json.loads(raw)
    if 'witnesses' in j and isinstance(j['witnesses'],list):
     v=j.pop('witnesses');j['archivedWitnessArrayOmitted']={'count':len(v),'sourceFileSHA':original,'reproduceWith':str(f.parent)};raw=json.dumps(j,indent=2).encode();trim=True
   except Exception:pass
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'originalSHA':original,'trimmedSolverWitnesses':trim,'bytes':len(raw)})
b=(D/'evidence1900.zip').read_bytes();parts=[]
for i in range(0,len(b),285000):
 q=b[i:i+285000];p=D/f'evidence1900.part{i//285000:02d}';p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'evidence1900.zip') as z:
 assert z.testzip() is None
 assert all(H(z.read(r['file']))==r['sha256'] for r in rows)
(D/'evidence1900.json').write_text(json.dumps({'scope':'Exact research receipts/scripts, including explicit diagnostics; solver witness arrays omitted only where regenerable. No release.','zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2))
print(len(rows),len(b),len(parts),H(b))
