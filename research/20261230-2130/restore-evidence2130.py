from pathlib import Path
import hashlib,sys,json,zipfile,io
D=Path(sys.argv[1]);name=sys.argv[2];O=Path(sys.argv[3]);q=json.load(open(D/(name+'.json')));H=lambda b:hashlib.sha256(b).hexdigest();parts=[]
for r in q['parts']:
 b=(D/r['file']).read_bytes();assert len(b)==r['bytes']and H(b)==r['sha256'];parts.append(b)
b=b''.join(parts);assert len(b)==q['bytes']and H(b)==q['zipSHA']
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip() is None
 for r in q['files']:
  p=O/r['file'];assert Path(r['file']).is_relative_to('.') and not Path(r['file']).is_absolute() and '..' not in Path(r['file']).parts
  raw=z.read(r['file']);assert len(raw)==r['bytes'] and H(raw)==r['sha256']
  if p.exists():assert H(p.read_bytes())==r['sha256'],p
  else:p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(raw)
print('Verified restoration',len(q['files']),q['zipSHA'])
