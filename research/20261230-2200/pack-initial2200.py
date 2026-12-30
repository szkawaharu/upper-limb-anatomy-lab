from pathlib import Path
import json,hashlib,zipfile
D=Path('work2200archive');H=lambda b:hashlib.sha256(b).hexdigest();files=[]
for d,pats in [('work2200interp',['*.py','*.json','*/receipt.json','*/dimension.json']),('work2200rig',['*.mjs','*.cjs','*.py','*.json','*.json.gz']),('work2130storage',['duplicate-manifest2130.json'])]:
 for pat in pats:
  for f in Path(d).glob(pat):
   if f.is_file()and not f.is_symlink()and f.name!='dedup-candidates2200.json':files.append(f)
rows=[]
with zipfile.ZipFile(D/'initial2200.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for f in sorted(set(files)):
  b=f.read_bytes();z.writestr(str(f),b);rows.append({'file':str(f),'sha256':H(b),'bytes':len(b)})
b=(D/'initial2200.zip').read_bytes();parts=[]
for p in D.glob('initial2200.part*'):p.unlink()
for i in range(0,len(b),285000):
 p=D/f'initial2200.part{i//285000:02d}';q=b[i:i+285000];p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'initial2200.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/'initial2200.json').write_text(json.dumps({'scope':'Exact research initial 1.125–1.1875 stored linear and rigid bounds plus WebKit rig and source-verifiable stock replay receipts. No release.','zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
