"""Recover exact rebase basis and static/endpoint research alternatives from
lossless row replacements. Requires earlier 0000 basis and start F64 and
latest 0030 endpoints. Verify each byte-level array identity; no geometry
reconstruction or interpolation used for these files."""
from pathlib import Path
import numpy as np,json,hashlib
r=Path(__file__).parent;H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
m=json.load(open(r/'basis-sparse-replace0030.json'));old=r.parent/'recover0000/parametric-pose90-linear-basis0000.npz';assert H(old)==m['baseSHA'];a=np.load(old);d=np.load(r/'basis-sparse-replace0030.npz');assert H(r/'basis-sparse-replace0030.npz')==m['deltaSHA'];W=a['W'].copy();W[d['index']]=d['W'];assert hashlib.sha256(W.tobytes()).hexdigest()==m['newW_SHA'];assert hashlib.sha256(a['fixed'].tobytes()).hexdigest()==m['fixedSHA'];np.savez_compressed(r/'parametric-pose90-linear-basis0030.npz',W=W,fixed=a['fixed'])
for row in json.load(open(r/'recovery-patches0030.json'))['rows']:
 base=r/row['base'];assert H(base)==row['baseSHA'];p=r/row['patch'];assert H(p)==row['patchSHA'];a=np.load(base);d=np.load(p);out={}
 for k,v in row['arrays'].items():
  x=a[k].copy();x[d[k+'_index']]=d[k+'_rows'];assert hashlib.sha256(x.tobytes()).hexdigest()==v['fullArraySHA'];out[k]=x
 np.savez_compressed(r/row['target'],**out);print(row['target'],H(r/row['target']),'exact array bytes verified')
