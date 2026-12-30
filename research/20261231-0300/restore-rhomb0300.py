from pathlib import Path
import json,zipfile,hashlib,sys,io
D=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest();q=json.load(open(D/'rhomb-payload0300.json'));b=(D/'rhomb-payload0300.zip').read_bytes();assert len(b)==q['bytes']and H(b)==q['zipSHA']
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None and set(z.namelist())=={x['file']for x in q['files']}
 for x in q['files']:
  assert Path(x['file']).name==x['file'];v=z.read(x['file']);assert len(v)==x['bytes']and H(v)==x['sha256'];p=O/x['file']
  if p.exists():assert H(p.read_bytes())==x['sha256']
  else:p.write_bytes(v)
print('Exact rhomb partial diagnostic payload verified',q['zipSHA'])
