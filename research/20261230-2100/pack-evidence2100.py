"""Exact restoration/validation receipts and compact deltas. Partial and
failed diagnostics remain explicitly nonaccepted. Large reproducible
binary geometry/cache arrays are regenerated from archived field/source."""
from pathlib import Path
import hashlib,json,zipfile
D=Path('work2100archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set();excluded=[]
def add(pat):
 for p in Path('.').glob(pat):
  if p.is_file()and not p.is_symlink():
   if p.stat().st_size<950000:files.add(p)
   else:excluded.append({'file':str(p),'sha256':H(p.read_bytes()),'bytes':p.stat().st_size,'reason':'large regenerable diagnostic; exact grids and compact delta/source retained'})
for d in ['work2100forward','work2100forwardfix','work2100forwardbonefix','work2100nextfixed','work2100nextfixed/strict','work2100seedhigh']+[f'work2100a{x.replace(".","_")}'for x in ['1.05078125','1.0546875','1.05859375','1.078125','1.09375','1.109375']]:
 for p in ['*.py','*.sh','*.json','*.log','vertex-delta-*.npz','actual-correspondence-*.json.gz','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','bone-cache-*/receipt.json','minslack-pose-*/*split.json','holdfit35-pose-*/*split.json']:add(d+'/'+p)
for p in ['*.py','*.sh','harmonic-*.json','bridge-*-neighbors.json','bone-cache-*/receipt.json']:add('work2100advance/'+p)
for p in ['*.py','*.sh','*.json','owner-robust-*/receipt.json','bone-owner-*.log']:add('work2100interp/'+p)
for d in ['work2100runtime','work2100idealruntime','work2100idealqa1_05078125','work2100idealqa1_05859375','work2100runtimebench']:
 for p in ['*.py','*.sh','*.mjs','*.json','*.log','actualowner-pose-*/*split.json','idealowner-pose-*/*split.json','idealowner-pose-*/compact-common-metrics1200.json','bone-cache-*/receipt.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz']:add(d+'/'+p)
rows=[]
with zipfile.ZipFile(D/'evidence2100.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes()
  if f.suffix=='.json':
   try:json.loads(raw)
   except Exception:continue
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'bytes':len(raw)})
b=(D/'evidence2100.zip').read_bytes();parts=[]
for p in D.glob('evidence2100.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'evidence2100.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'evidence2100.zip')as z:assert z.testzip() is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'evidence2100.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'excludedRegenerable':excluded,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
