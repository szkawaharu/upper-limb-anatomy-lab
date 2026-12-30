from pathlib import Path
import json,hashlib,zipfile
D=Path('work0200archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
for dn in ['work0200target','work0200far','work0200repair','work0200farrepair','work0200slidesafe','work0200smooth','work0200guard','work0200axis','work0200midA','work0200midB','work0200midC','work0200midCfix','work0200harm']:
 for pat in ['*.py','*.sh','*.json','vertex-delta-*.npz','increment-*.npz','prism-pose-*/*split.json','prism-pose-*/compact-common-metrics1200.json','independent-pose-*/*split.json','bone-cache-*/receipt.json','holdfit35-pose-*/*split.json','minslack-pose-*/*split.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','strict/*.json','strict/vertex-delta-*.npz','*.log']:
  for p in Path(dn).glob(pat):
   if p.is_file()and p.stat().st_size<1800000 and not p.name.startswith('all-shared-pairs')and 'possible'not in p.name:files.add(p)
for f in ['xor-field0200.py','xor-fields0200.zip','xor.log','source-cache-delta0200.py','source-cache-delta0200.npz','source-cache-delta0200.json']:
 p=D/f;assert p.is_file(),p;files.add(p)
# Full stock arrays regenerated from source hash verified CPU replay, no duplication.
name='cycle0200';rows=[];seen={};aliases=[]
with zipfile.ZipFile(D/f'{name}.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(files):
  b=p.read_bytes()
  if p.suffix=='.json':
   try:json.loads(b)
   except Exception:continue
  h=H(b)
  if h in seen:aliases.append({'source':seen[h],'target':str(p),'bytes':len(b),'sha256':h});continue
  seen[h]=str(p);z.writestr(str(p),b);rows.append({'file':str(p),'bytes':len(b),'sha256':h})
 q=D/'aliases0200.json';q.write_text(json.dumps({'scope':'Exact byte-identical archive duplicates restored without overwrite','aliases':aliases},indent=2))
 for p in [q,D/'restore-aliases0200.py']:
  b=p.read_bytes();z.writestr(str(p),b);rows.append({'file':str(p),'bytes':len(b),'sha256':H(b)})
b=(D/f'{name}.zip').read_bytes();parts=[]
for old in D.glob(f'{name}.part*'):old.unlink()
for i in range(0,len(b),285000):
 p=D/f'{name}.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/f'{name}.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/f'{name}.json').write_text(json.dumps({'scope':'Exact sampled research proofs, failed candidate diagnostics and lossless field recovery. Only complete endpoint proofs qualify samples. No release.','zipSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print(name,len(rows),len(b),len(parts),H(b))
