"""Exact durable research evidence. Include source/delta/receipts/script
hashes; partial and rejected diagnostics are not qualified candidates."""
from pathlib import Path
import hashlib,json,zipfile
D=Path('work2030archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set();excluded=[]
def add(pat):
 for p in Path('.').glob(pat):
  if p.is_file() and not p.is_symlink():
   if p.stat().st_size<900000:files.add(p)
   else:excluded.append({'file':str(p),'sha256':H(p.read_bytes()),'bytes':p.stat().st_size,'reason':'large regenerable diagnostic; exact selected fields/deltas retained separately'})
for d in ['work2030a0_953125','work2030a0_984375','work2030a1_015625','work2030a1_03125','work2030a1_046875']:
 for p in ['*.py','*.json','vertex-delta-*.npz','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/*bone-fast2000.json','prism-pose-*/compact-common-metrics1200.json']:add(d+'/'+p)
for p in ['*.py','*.sh','harmonic-*.json','bridge-*-neighbors.json','metrics-*.log']:add('work2030advance/'+p)
for p in ['*.py','*.sh','*.json','linear-*/receipt.json','linear-*/dimension.json','owner-robust-*/receipt.json']:add('work2030interp/'+p)
for p in ['*.py','*.json','base-*/receipt.json','reuse-*/receipt.json','new-*/receipt.json','repair-*/receipt.json']:add('work2030fastbone/'+p)
for p in ['*.py','*.json','base/*.json','seed/*.json','seed/vertex-delta-*.npz','base/bridge-pose-*/*split.json','seed/prism-pose-*/*split.json']:add('work2030forward/'+p)
for p in ['*.py','*.json','actual-correspondence-*.json.gz','holdfit35-pose-*/*split.json']:add('work2030fit/'+p)
for p in ['*.py','*.json','vertex-delta-*.npz','additional-delta-*.npz','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','linear-*/receipt.json','linear-*/dimension.json']:add('work2030linearfix/'+p)
rows=[]
with zipfile.ZipFile(D/'bridge-evidence2030.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes()
  # Files written concurrently may be partial; skip invalid JSON and do not treat partial receipts as pass.
  if f.suffix=='.json':
   try:json.loads(raw)
   except Exception:continue
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'bytes':len(raw)})
b=(D/'bridge-evidence2030.zip').read_bytes();parts=[]
for p in D.glob('bridge-evidence2030.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'bridge-evidence2030.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'bridge-evidence2030.zip')as z:assert z.testzip() is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'bridge-evidence2030.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'excludedRegenerable':excluded,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
