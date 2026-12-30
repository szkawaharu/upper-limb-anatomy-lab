import json,hashlib,zipfile,io,sys
from pathlib import Path
T=Path(sys.argv[1]);W=Path(sys.argv[2]);H=lambda b:hashlib.sha256(b).hexdigest();m=json.loads((T/'cycle0800.json').read_text());chunks=[]
for p in m['parts']:
 b=(T/p['name']).read_bytes();assert H(b)==p['sha256']and len(b)==p['bytes'];chunks.append(b)
raw=b''.join(chunks);assert H(raw)==m['zipSHA256']and len(raw)==m['zipBytes']
with zipfile.ZipFile(io.BytesIO(raw))as z:
 assert set(z.namelist())=={p['path']for p in m['files']}
 for p in m['files']:
  name=p['path'];assert not name.startswith('/')and '..' not in Path(name).parts;b=z.read(name);assert H(b)==p['sha256']and len(b)==p['bytes'];f=W/name;f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(b)
print('verified',len(m['files']),m['zipSHA256'])
