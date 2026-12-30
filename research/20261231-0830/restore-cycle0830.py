from pathlib import Path
import sys,json,hashlib,zipfile,io
R=Path(sys.argv[1]);W=Path(sys.argv[2]);W.mkdir(parents=True,exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();d=json.loads((R/'cycle0830.json').read_text());chunks=[]
for x in d['parts']:
 b=(R/x['file']).read_bytes();assert len(b)==x['bytes'] and H(b)==x['sha256'];chunks.append(b)
b=b''.join(chunks);assert len(b)==d['bytes'] and H(b)==d['sha256']
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None and set(z.namelist())=={x['file']for x in d['files']}
 for x in d['files']:
  p=W/x['file'];assert '..'not in Path(x['file']).parts and not Path(x['file']).is_absolute();v=z.read(x['file']);assert len(v)==x['bytes'] and H(v)==x['sha256'];p.parent.mkdir(parents=True,exist_ok=True)
  if p.exists():assert H(p.read_bytes())==x['sha256']
  else:p.write_bytes(v)
print('verified',len(d['files']),d['sha256'])
