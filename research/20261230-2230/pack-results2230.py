from pathlib import Path
import json,hashlib,zipfile
D=Path('work2230archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
for d in ['work2230advance','work2230seedtools','work2230a1_203125','work2230alt1_203125','work2230seed1_203125','work2230seed1_234375','work2230a1_234375','work2230interp']:
 for pat in ['*.py','*.sh','*.json','vertex-delta-*.npz','additional-delta-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','independent-pose-*/*split.json','bone-cache-*/receipt.json','bridge-pose-*/*split.json','prism-*-witness.json.gz','*/receipt.json','*/dimension.json']:
  for f in Path(d).glob(pat):
   # Preserve the exact small selected delta even when symlinked to other archived content.
   if f.is_file() and f.stat().st_size<950000:files.add(f)
for f in [Path('work2230recover/recovery-proof2230.json'),Path('work2230fastrestore/fast-source-proof2230.json')]:files.add(f)
rows=[]
with zipfile.ZipFile(D/'results2230.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for f in sorted(files):
  b=f.read_bytes()
  if f.suffix=='.json':
   try:json.loads(b)
   except Exception:continue
  z.writestr(str(f),b);rows.append({'file':str(f),'bytes':len(b),'sha256':H(b)})
b=(D/'results2230.zip').read_bytes();parts=[]
for p in D.glob('results2230.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'results2230.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/'results2230.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'results2230.json').write_text(json.dumps({'scope':'Exact compact recovery and separately labeled current sample diagnostics, never acceptance by archive','zipSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
