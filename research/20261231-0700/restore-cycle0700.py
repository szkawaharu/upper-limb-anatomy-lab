from pathlib import Path
import json,hashlib,gzip,zipfile,io,sys
D=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
def get(name):
 q=json.load(open(D/f'{name}.json'));b=b''.join((D/x['file']).read_bytes()for x in q['parts']);assert len(b)==q['bytes']and H(b)==q['sha256']
 for x in q['parts']:
  p=(D/x['file']).read_bytes();assert len(p)==x['bytes']and H(p)==x['sha256']
 print(name,q['sha256']);return b,q
b,q=get('cycle-audits0700');a=json.loads(gzip.decompress(b));assert sorted(a)==q['files']
for n,v in a.items():
 p=O/n;assert p.resolve().is_relative_to(O.resolve());p.parent.mkdir(exist_ok=True,parents=True);p.write_text(json.dumps(v))
b,q=get('extra-recovery0700')
with zipfile.ZipFile(io.BytesIO(b))as z:
 assert z.testzip()is None and set(z.namelist())=={x['file']for x in q['files']}
 for x in q['files']:
  p=O/x['file'];assert p.resolve().is_relative_to(O.resolve());p.parent.mkdir(exist_ok=True,parents=True);v=z.read(x['file']);assert len(v)==x['bytes']and H(v)==x['sha256'];p.write_bytes(v)
print('exact audit and selected raw restoration complete',len(a),len(q['files']))
