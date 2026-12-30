from pathlib import Path
import json,hashlib,zipfile,io
r=Path(__file__).parent;o=Path('/tmp/raw-render0830');o.mkdir(exist_ok=True);d=json.loads((r/'raw-render0830.json').read_text());H=lambda x:hashlib.sha256(x).hexdigest()
chunks=[]
for x in d['parts']:
 b=(r/x['file']).read_bytes();assert len(b)==x['bytes'] and H(b)==x['sha256'];chunks.append(b)
b=b''.join(chunks);assert len(b)==d['bytes'] and H(b)==d['zipSHA']
with zipfile.ZipFile(io.BytesIO(b))as z:
 for x in d['files']:
  v=z.read(x['file']);assert len(v)==x['bytes'] and H(v)==x['sha256'];(o/x['file']).write_bytes(v)
print('restored',len(d['files']),d['zipSHA'])
