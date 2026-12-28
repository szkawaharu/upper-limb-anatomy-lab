"""Reconstruct all exact p53 CPU muscle pose arrays from pinned binary parts.
Usage: python restore-p53-pack-0430.py MANIFEST NEUTRAL_DIR OUTPUT_DIR
NEUTRAL_DIR supplies the prior exact 0-degree source arrays (id-0.f32 or
0-id-positions.bin). The manifest validates SHA256 of every reference and
reconstructed array. No production use or clinical claim."""
import json,hashlib,sys,zlib
from pathlib import Path
import numpy as np
p=Path(sys.argv[1]);n=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
m=json.loads(p.read_text());H=lambda b:hashlib.sha256(b).hexdigest()
data=[]
for item in m['parts']:
 f=p.parent/item['name']
 if not f.exists():f=p.parent/('v077-20261229-0430-'+item['name'])
 b=f.read_bytes();assert len(b)==item['bytes'] and H(b)==item['sha'];data.append(b)
blob=b''.join(data);assert len(blob)==m['bytes'] and H(blob)==m['sha'];cache={}
for row in m['rows']:
 a=row['offset'];c=blob[a:a+row['length']];assert H(c)==row['packedSha']
 ref=None
 if row['base'] is not None:
  k=(row['base'],row['id'])
  if k not in cache:
   assert row['base']==0
   f=n/(row['id']+'-0.f32')
   if not f.exists():f=n/('0-'+row['id']+'-positions.bin')
   cache[k]=f.read_bytes()
  ref=cache[k];assert H(ref)==row['baseSha']
 if row['mode']=='raw-zlib':b=zlib.decompress(c)
 else:
  x=np.frombuffer(zlib.decompress(c),dtype='u1').reshape(4,-1).T.copy().view('<u4').reshape(-1,3)
  d=((x>>1)^(-(x&1).astype('<i4'))).astype('<u4');y=np.cumsum(d,axis=0,dtype='<u4')
  if ref is not None:y=(y+np.frombuffer(ref,'<u4').reshape(-1,3)).astype('<u4')
  b=y.tobytes()
 assert H(b)==row['sha'] and len(b)==row['bytes'];cache[(row['elev'],row['id'])]=b
 (out/(str(row['elev'])+'-'+row['id']+'-positions.bin')).write_bytes(b)
print('Recovered',len(m['rows']),'exact pose arrays; manifest SHA256',m['sha'])
