"""Exact actual owner bridge (midpoint) and held qualified anchor residual
(next pose), plus actual harmonic snapshots. Store byte-verified fields;
no qualification by archive."""
from pathlib import Path
import hashlib,json,zipfile
D=Path('work2230archive');H=lambda b:hashlib.sha256(b).hexdigest();files=[]
for a in ['1.203125','1.234375']:
 for m in ['fixed','slide']:
  for k in ['main','local','fine']:
   p=Path('work2230advance')/(f'bridge-fine-{m}-{a}.npz'if k=='fine'else f'bridge-field-{m}-{a}-{k}.npz');assert p.is_file();files.append(p)
rows=[]
with zipfile.ZipFile(D/'fields2230.zip','w',zipfile.ZIP_DEFLATED,compresslevel=5)as z:
 for f in sorted(files):
  b=f.read_bytes();z.writestr(str(f),b);rows.append({'file':str(f),'sha256':H(b),'bytes':len(b)})
b=(D/'fields2230.zip').read_bytes();parts=[]
for p in D.glob('fields2230.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'fields2230.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/'fields2230.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'fields2230.json').write_text(json.dumps({'scope':__doc__,'parts':parts,'files':rows,'bytes':len(b),'zipSHA':H(b),'releaseReady':False},indent=2));print(len(b),len(parts),H(b))
