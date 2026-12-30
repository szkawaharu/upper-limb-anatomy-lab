"""Exact binary reconstruction data for measured 1.125–1.1875
intermediate bridge fields and separate 1.21875 diagnostic fields.
Source, exact chart, rig and older anchors verified in prior recovery.
All archived byte hashes validated; do not infer qualification."""
from pathlib import Path
import hashlib,json,zipfile
D=Path('work2200archive');H=lambda b:hashlib.sha256(b).hexdigest();fs=[]
for a in ['1.140625','1.15625','1.171875']:
 for m in ['fixed','slide']:
  for k in ['main','local','fine']:
   p=Path('work2200advance')/(f'bridge-fine-{m}-{a}.npz'if k=='fine'else f'bridge-field-{m}-{a}-{k}.npz');assert p.exists();fs.append(p)
for m in ['fixed','slide']:
 for k in ['main','local','fine']:
  p=Path('work2200next')/(f'minslack-fine-{m}-1.21875.npz'if k=='fine'else f'minslack-field-{m}-1.21875-{k}.npz');assert p.exists();fs.append(p)
# acceptable recovered endpoint masks are separately archived, true owner fields stored in main.
rows=[]
with zipfile.ZipFile(D/'fields2200.zip','w',zipfile.ZIP_DEFLATED,compresslevel=5)as z:
 for f in sorted(fs):
  b=f.read_bytes();z.writestr(str(f),b);rows.append({'file':str(f),'sha256':H(b),'bytes':len(b)})
b=(D/'fields2200.zip').read_bytes();parts=[]
for p in D.glob('fields2200.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'fields2200.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'bytes':len(v),'sha256':H(v)})
with zipfile.ZipFile(D/'fields2200.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'fields2200.json').write_text(json.dumps({'scope':__doc__,'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
