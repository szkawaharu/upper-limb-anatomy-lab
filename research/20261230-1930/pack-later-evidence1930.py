from pathlib import Path
import hashlib,json,zipfile
D=Path('work1930archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
def add(pattern):
 for p in Path('.').glob(pattern):
  if p.is_file() and not p.is_symlink():files.add(p)
for d in ['work1930hi875','work1930hi9375','work1930bonefix875','work1930bonefix9375','work1930bridge859','work1930m859','work1930m890','work1930m906','work1930m921']:
 for p in ['*.py','*.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','vertex-delta-*.npz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/*bone1200.json','prism-pose-*/compact-common-metrics1200.json']:add(d+'/'+p)
for p in ['*.py','minslack-*.json','holdfit35-*-neighbors.json','intermediate-*-neighbors.json','bridge-*-neighbors.json','joint-solve-*.json','joint-0.*.json','harmonic-*.json']:add('work1930advance/'+p)
for p in ['*.py','*.json']:add('work1930bonefix/'+p)
for p in ['*.py','owner-*.json','bone-rigid-*.json','material-*.json','interp-*-0.84375-0.859375.json','interp-*-0.859375-0.875.json','interp-*-0.875-0.875.json','interp-*-0.9375-0.9375.json','linear-*/receipt.json','linear-*/dimension.json','linear-contact-proof*.json']:add('work1930interp/'+p)
rows=[]
with zipfile.ZipFile(D/'later-evidence1930.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes();original=H(raw);trim=False
  if f.suffix=='.json' and len(raw)>350000:
   try:
    j=json.loads(raw)
    if 'witnesses' in j and isinstance(j['witnesses'],list):
     v=j.pop('witnesses');j['archivedWitnessArrayOmitted']={'count':len(v),'sourceFileSHA':original,'reproduceWith':str(f.parent)};raw=json.dumps(j,indent=2).encode();trim=True
   except Exception:pass
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'originalSHA':original,'trimmedSolverWitnesses':trim,'bytes':len(raw)})
b=(D/'later-evidence1930.zip').read_bytes();parts=[]
for i in range(0,len(b),285000):
 p=D/f'later-evidence1930.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'later-evidence1930.zip') as z:
 assert z.testzip() is None and all(H(z.read(r['file']))==r['sha256'] for r in rows)
(D/'later-evidence1930.json').write_text(json.dumps({'scope':'Later measured samples and diagnostics; partial receipts remain partial; exact source coefficients separate.','zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
