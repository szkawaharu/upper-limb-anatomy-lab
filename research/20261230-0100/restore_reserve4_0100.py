"""Exact sparse restore of 88, 89, 90 endpoints from previous verified F64
archives and the reserve4 time-linear correction. Verify per-array hashes.
Paths: pass prior directory, current directory; no network or new fitting."""
from pathlib import Path
import numpy as np,json,hashlib,sys
old,r=map(Path,sys.argv[1:3]);H=lambda b:hashlib.sha256(b).hexdigest();delta=np.load(r/'reserve4-linear-delta0100.npz');assert H((r/'reserve4-linear-delta0100.npz').read_bytes())=='75d8b57af23b62d5c2692ff9bf3eacbb54bbb37630e75cbdfa8cb1c988bcd0ee';meta=json.load(open(r/'endpoints-arrays0100.json'))
for a,n in [(88,'reverse-88-quadratic3_0030.npz'),(89,'reserve3-89-endpoint0030.npz'),(90,'reserve3-static0030.npz')]:
 p=np.load(old/n);ks=['positions0','positions7','positions8','positions9'];v=np.concatenate([p[k]for k in ks]);v[delta['index']]+=(90-a)*delta['velocity'];o=0;out={}
 for k in ks:
  z=v[o:o+len(p[k])];assert H(z.tobytes())==meta[str(a)][k];out[k]=z;o+=len(p[k])
 target=r/f'reserve4-{a}-endpoint0100.npz';np.savez_compressed(target,**out);print(a,H(target.read_bytes()))
