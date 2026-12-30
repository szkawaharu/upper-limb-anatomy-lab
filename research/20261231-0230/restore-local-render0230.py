from pathlib import Path
import json,hashlib,zipfile,io,sys
D=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest();q=json.load(open(D/'local-render-payload0230.json'));parts=[]
for r in q['parts']:
 b=(D/r['file']).read_bytes();assert len(b)==r['bytes']and H(b)==r['sha256'];parts.append(b)
b=b''.join(parts);assert len(b)==q['bytes']and H(b)==q['zipSHA']
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None and set(z.namelist())=={x['file']for x in q['files']}
 for x in q['files']:
  assert Path(x['file']).name==x['file'];b=z.read(x['file']);assert H(b)==x['sha256']and len(b)==x['bytes'];p=O/x['file']
  if p.exists():assert H(p.read_bytes())==x['sha256']
  else:p.write_bytes(b)
m=json.load(open(O/'trap-compare-manifest.json'));assert m["vertices"]==13455 and len(m["rows"])==2
print('Exact local source topology diagnostic payload verified',len(q['files']),q['zipSHA'])
