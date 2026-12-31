"""Refine a fixed boundary region only, with no change to exact parent H4 field."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid0100');tag='middle-trap-localh2-base0100'
seed='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2'
a=np.load(D/(seed+'.npz'));lo=np.array([-24.,332,56]);n=np.array([17,15,15]);h=2.
nodes=np.indices(tuple(n)).reshape(3,-1).T*h+lo;hi=nodes.max(0)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(nodes,a['lo'],a['n'],4.);base=np.einsum('ij,ijk->ik',w,a['field'][j])
# Conservatively lock all local nodes supported by any true locked coarse node.
fixed=np.flatnonzero(((nodes==lo)|(nodes==hi)).any(1)|np.any(np.isin(j,a['pinScapula'])&(w>0),axis=1));free=np.setdiff1d(np.arange(len(nodes)),fixed)
np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,referenceRotation=a['referenceRotation'],fixed=fixed,free=free,base=base,pinScapula=fixed)
r=dict(seed=seed,tag=tag,patchLo=lo.tolist(),patchHi=hi.tolist(),fixedNodes=len(fixed),freeNodes=len(free),fieldSHA=hashlib.sha256(base.tobytes()).hexdigest(),releaseReady=False)
(G/(tag+'.json')).write_text(json.dumps(r,indent=2));print(r)
