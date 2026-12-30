from pathlib import Path
import json,hashlib,zipfile
D=Path('work2300archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set();A=Path('work2230a1_203125');F=Path('work2300')
for pat in ['endpoint-proof2000.json','ideal-*.json','material-component-*.json','prism-*-contact.json','prism-*-neighbors.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','prism-pose-*/compact-common-metrics1200.json','prism-pose-*/*split.json','independent-pose-*/*split.json','bone-cache-*/receipt.json']:
 files.update(p for p in A.glob(pat)if p.is_file())
for pat in ['*.py','*.json','source-label-union2300.npz']:
 files.update(p for p in F.glob(pat)if p.is_file())
for d in ['work2230interp']:
 for pat in ['*.py','*.json','linear-*/receipt.json','owner-robust-*/receipt.json']:
  files.update(p for p in Path(d).glob(pat)if p.is_file())
def pack(name,files):
 rows=[]
 with zipfile.ZipFile(D/f'{name}.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for f in sorted(files):
   b=f.read_bytes();z.writestr(str(f),b);rows.append({'file':str(f),'bytes':len(b),'sha256':H(b)})
 b=(D/f'{name}.zip').read_bytes();parts=[]
 for i in range(0,len(b),285000):
  p=D/f'{name}.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
 with zipfile.ZipFile(D/f'{name}.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
 (D/f'{name}.json').write_text(json.dumps({'scope':'Exact sampled proof and recovery cache. No production or clinical qualification.','zipSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print(name,len(rows),len(b),len(parts),H(b))
pack('midproof2300',files)
files={p for p in F.glob('bone-compact-*/*')if p.is_file()};pack('bonecompact2300',files)
