from pathlib import Path
import hashlib,json,zipfile
D=Path('work1930archive');H=lambda b:hashlib.sha256(b).hexdigest();files=set()
def add(pattern):
 for p in Path('.').glob(pattern):
  if p.is_file() and not p.is_symlink():files.add(p)
for p in ['*.py','*.json','prism-*-nonshared-witness.json.gz','prism-*-shared-witness.json.gz','vertex-delta-*.npz','independent-pose-*/*split.json','prism-pose-*/*split.json','prism-pose-*/*bone1200.json','prism-pose-*/compact-common-metrics1200.json']:add('work1930mid/'+p)
for p in ['midpoint-field-*-reserve-local1900.json','midpoint-reserve-tight-*.json','midpoint-*-neighbors.json','prep-axis1930.py','solve-axis1930.py','midpoint-predict1930.py','eval-midpoint1930.py']:add('work1930advance/'+p)
for p in ['*.py','support-*.json','interp-*-0.8125-0.828125.json','interp-*-0.828125-0.84375.json','material-composed-local1930.json','linear-contact-proof1930.json','linear-*/receipt.json','linear-*/dimension.json']:add('work1930interp/'+p)
rows=[]
with zipfile.ZipFile(D/'mid-evidence1930.zip','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for f in sorted(files):
  raw=f.read_bytes();z.writestr(str(f),raw);rows.append({'path':str(f),'bytes':len(raw),'sha256':H(raw)})
b=(D/'mid-evidence1930.zip').read_bytes();parts=[]
for i in range(0,len(b),285000):
 q=b[i:i+285000];p=D/f'mid-evidence1930.part{i//285000:02d}';p.write_bytes(q);parts.append({'file':p.name,'bytes':len(q),'sha256':H(q)})
with zipfile.ZipFile(D/'mid-evidence1930.zip') as z:
 assert z.testzip() is None and all(H(z.read(r['path']))==r['sha256'] for r in rows)
(D/'mid-evidence1930.json').write_text(json.dumps({'scope':'Midpoint numerical pass and stored-linear motion certificates; research only','zipSHA':H(b),'bytes':len(b),'parts':parts,'files':rows,'releaseReady':False},indent=2));print(len(rows),len(b),len(parts),H(b))
