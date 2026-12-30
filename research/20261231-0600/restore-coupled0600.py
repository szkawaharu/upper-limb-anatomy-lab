from pathlib import Path
import json,hashlib,zipfile,io,sys,subprocess
D=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest();prior=D.parent/'20261231-0500';subprocess.run([sys.executable,str(prior/'restore-moving0500.py'),str(prior),str(O)],check=True);q=json.load(open(D/'coupled-payload0600.json'));parts=[]
for r in q['parts']:
 b=(D/r['file']).read_bytes();assert len(b)==r['bytes']and H(b)==r['sha256'];parts.append(b)
b=b''.join(parts);assert len(b)==q['bytes']and H(b)==q['zipSHA']
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None and set(z.namelist())=={x['file']for x in q['files']}
 for x in q['files']:
  assert Path(x['file']).name==x['file'];b=z.read(x['file']);assert H(b)==x['sha256']and len(b)==x['bytes'];p=O/x['file']
  if p.exists():assert H(p.read_bytes())==x['sha256']
  else:p.write_bytes(b)
print('Exact global transport payload verified',q['zipSHA'])
