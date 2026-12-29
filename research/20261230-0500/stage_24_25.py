from pathlib import Path as P
import zipfile,tarfile,hashlib,json,lzma,io
H=lambda b:hashlib.sha256(b).hexdigest()
R=P('replay')
def put(path,b,expected=None):
 p=R/path; p.parent.mkdir(parents=True,exist_ok=True)
 if expected:assert H(b)==expected,(path,H(b),expected)
 if p.exists():
  if p.read_bytes()!=b: print('conflict preserved',path,flush=True);return
 else:p.write_bytes(b)
src24=next(P('library24').glob('*.zip'));assert hashlib.file_digest(open(src24,'rb'),'sha256').hexdigest()=='6119b07a47a580829553ca6eaab5b84a18404e00b9c0f91035300078018b4895'
z=zipfile.ZipFile(src24);d=json.loads(z.read('SHA256_MANIFEST.json'))
a='user-review-1222/0730/'
for n in [n for n in d if n.startswith('geometry/')]:
 b=z.read(n); assert H(b)==d[n]['sha256'] and len(b)==d[n]['bytes']
 q=a+n[9:];put(q,b,d[n]['sha256'])
 if n.endswith('.xz'):put(q[:-3],lzma.decompress(b))
n='v2/1330-pinned-runtime-and-tools.tar.gz';b=z.read(n);m=json.loads(z.read('v2/V2_MANIFEST.json'));assert H(b)==m[n]['sha256'] and len(b)==m[n]['bytes'];print('runtime tar SHA',H(b),flush=True)
with tarfile.open(fileobj=io.BytesIO(b)) as tf:
 for t in tf.getmembers():
  if t.isfile():
   n=t.name.removeprefix('./')
   if n.startswith('/') or '..' in P(n).parts: raise ValueError(n)
   put(n,tf.extractfile(t).read())
print('runtime staged',flush=True)
z=zipfile.ZipFile(next(P('library25').glob('*1700.zip')));m=json.loads(z.read('manifest.json'));print('1700 manifest keys',m.keys(),flush=True)
with z.open('1700_trap_continuation.tar')as f,tarfile.open(fileobj=f,mode='r|')as t:
 for item in t:
  if item.isfile():
   name=P(item.name).name
   if name in ['1700-combined90-build.json','ac-1700-combined90-manifest.json','combined90-trap-tail.bin']:
    b=t.extractfile(item).read();put('recovery1228-0100/work/p57-tail/'+name,b,'758ddebd9530e4357c1b11d2fff54837ab46ffc74d8a641662ffc666c0f049e2' if name.endswith('.bin') else None);print('p57 source tail',name,H(b),flush=True)
   elif name in ['1700-p57-87-88-core-halo-LP.npz','1700-p57-88-89-core-halo-LP.npz','1700-p57-89-90-temporal-area.npz']:
    b=t.extractfile(item).read();put('recovery1100/replay/shoulder/high/'+name,b);print('p57 exact reference',name,H(b),flush=True)
