"""New measured research-only endpoint and interpolation certificates, alternate
seed and unsuccessful higher-angle diagnostics, and storage restoration manifest.
Large reproducible mesh/cache arrays remain out of repository; source, field,
correction and hash receipts retained. No public or clinical qualification."""
from pathlib import Path
import hashlib,json,zipfile
D=Path('work2130archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set();excluded=[]
def add(pat,limit=950000):
 for p in Path('.').glob(pat):
  if p.is_file()and not p.is_symlink():
   if p.stat().st_size<limit:files.add(p)
   else:excluded.append({'file':str(p),'sha256':H(p.read_bytes()),'bytes':p.stat().st_size,'reason':'large regenerable diagnostic; exact grids and compact delta/source retained'})
for d in ['work2100a1_078125','work2100a1_09375','work2100a1_109375','work2100idealqa1_05859375','work2130seedfix','work2130component','work2130smooth','work2130higher']:
 for p in ['*.py','*.sh','*.json','vertex-delta-*.npz','additional-delta-*.npz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','bone-cache-*/receipt.json','bridge-pose-*/*split.json','holdfit35-pose-*/*split.json','minslack-pose-*/*split.json']:add(d+'/'+p)
for d in ['work2130interp','work2130ideal','work2130storage']:
 for p in ['*.py','*.json','*/receipt.json','*/dimension.json','idealowner-pose-*/*split.json']:add(d+'/'+p)
for d in ['work2130higher']:
 for p in ['harmonic-*.npz','bridge-*.npz','hold-*.npz','holdfit35-*.npz','minslack-*.npz']:add(d+'/'+p)
add('work2100interp/owner-bone-summary2100.json')
for p in ['*.py','*.sh','*.mjs','*.json','*.jpg','*.json.gz']:add('work2130render/'+p)
rows=[]
with zipfile.ZipFile(D/'evidence2130.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes()
  if f.suffix=='.json':
   try:json.loads(raw)
   except Exception:continue
  z.writestr(str(f),raw);rows.append({'file':str(f),'sha256':H(raw),'bytes':len(raw)})
b=(D/'evidence2130.zip').read_bytes();parts=[]
for p in D.glob('evidence2130.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'evidence2130.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'evidence2130.zip')as z:assert z.testzip() is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'evidence2130.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'excludedRegenerable':excluded,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
