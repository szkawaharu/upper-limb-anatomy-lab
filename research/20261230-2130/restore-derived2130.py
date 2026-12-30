"""Restore any exact missing duplicate from verified compressed backup."""
from pathlib import Path
import sys,json,hashlib,zstandard as zstd
D=Path('work2130storage');r=json.load(open(D/'duplicate-manifest2130.json'));H=lambda b:hashlib.sha256(b).hexdigest()
q=set(sys.argv[1:])
for x in r['groups']:
 f=Path(x['compressed']);b=f.read_bytes();assert H(b)==x['compressedSHA256'];v=zstd.ZstdDecompressor().decompress(b);assert H(v)==x['sha256']and len(v)==x['size']
 for name in x['deleted']:
  if q and name not in q:continue
  p=Path(name)
  if p.exists():assert H(p.read_bytes())==x['sha256'];continue
  p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(v);assert H(p.read_bytes())==x['sha256'];print('restored',name)
