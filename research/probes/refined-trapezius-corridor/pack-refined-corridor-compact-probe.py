'''Lossless alternate station package, local diagnostics only; V1 remains untouched.'''
import gzip,hashlib,json,numpy as np
from pathlib import Path
sha=lambda b:hashlib.sha256(b).hexdigest()
here=Path.cwd();src=here/'refined-corridor-local-probe-40f8c11e6fe0'
original=(src/'manifest.json').read_bytes()
assert sha(original)=='e0af10ad184c761b53ec2cb419fb7df311ed22b73402191d60f25dfe9c84232e'
m=json.loads(original);dest=here/'refined-corridor-compact-probe-40f8c11e6fe0';dest.mkdir(exist_ok=True)
z=lambda f:gzip.compress(f,mtime=0,compresslevel=6)
m['schema']='shoulder-corridor-probe-v2'
t=m['topology']; b=(src/t['file']).read_bytes();assert sha(b)==t['sha256']
c=z(b);t.update(file='faces.u32le.gz',gzipBytes=len(c),gzipSha256=sha(c));(dest/t['file']).write_bytes(c)
ref=None;compressed=0
for i,row in enumerate(m['rows']):
 for j,p in enumerate(row):
  source=(src/p['file']).read_bytes();assert sha(source)==p['gzipSha256']
  f=gzip.decompress(source);assert sha(f)==p['rawSha256'] and len(f)==m['vertices']*24
  raw=np.frombuffer(f,dtype=np.uint8).reshape(-1,8)
  if i==j==0:
   ref=raw.copy();p['codec']='plain';gz=z(f)
  else:
   p['codec']='base-xor-byte-transpose'
   shuffled=np.bitwise_xor(raw,ref).T.copy().tobytes();gz=z(shuffled)
   d=np.frombuffer(gzip.decompress(gz),dtype=np.uint8).reshape(8,-1).T
   assert np.bitwise_xor(d,ref).tobytes()==f
  p.update(gzipSha256=sha(gz),gzipBytes=len(gz));(dest/p['file']).write_bytes(gz);compressed+=len(gz)
manifest=(json.dumps(m,indent=2)+'\n').encode();(dest/'manifest.json').write_bytes(manifest)
(dest/'checks.json').write_bytes((src/'checks.json').read_bytes())
print(dest.name,sha(manifest),compressed,len(c))
