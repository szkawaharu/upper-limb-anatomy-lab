from pathlib import Path
import json,hashlib,zipfile
D=Path('work2330archive');P=Path('work2330raw');H=lambda x:hashlib.sha256(x).hexdigest();files=set();
for pat in ['slide-endpoint-proof2330.json','material-component-slide.json','component-clique-slide-*.json','bone-cache-slide/receipt.json','prism-slide-contact.json','prism-slide-neighbors.json','ideal-slide.json','prism-pose-1.25/compact-common-metrics1200.json','prism-pose-1.25/slide-split.json','independent-pose-1.25/slide-split.json','prism-slide-nonshared-witness.json.gz','prism-slide-shared-witness.json.gz','verify-slide2330.py','audit-slide2330.sh']:
 files.update(q for q in P.glob(pat)if q.is_file())
files.add(D/'paired-125-proof2330.json');files.update(q for q in Path('work2330future').glob('*neighbors.json')if q.is_file());files.update(q for q in Path('work2330future').glob('hold-pose-*/*split.json')if q.is_file())
name='final125-2330';rows=[]
with zipfile.ZipFile(D/f'{name}.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(files):
  b=p.read_bytes();z.writestr(str(p),b);rows.append({'file':str(p),'bytes':len(b),'sha256':H(b)})
b=(D/f'{name}.zip').read_bytes();parts=[]
for i in range(0,len(b),285000):
 p=D/f'{name}.part{i//285000:02d}';v=b[i:i+285000];p.write_bytes(v);parts.append({'file':p.name,'sha256':H(v),'bytes':len(v)})
with zipfile.ZipFile(D/f'{name}.zip')as z:assert z.testzip()is None and all(H(z.read(r['file']))==r['sha256']for r in rows)
(D/f'{name}.json').write_text(json.dumps({'scope':'Final 1.25 slide independent gates and paired sampled proof, plus explicitly unaccepted future diagnostic. Exact fields already in cycle2330.','zipSHA':H(b),'bytes':len(b),'files':rows,'parts':parts,'releaseReady':False},indent=2));print(name,len(rows),len(b),len(parts),H(b))
