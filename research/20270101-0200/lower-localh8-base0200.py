"""Unchanged, exact nested H8 local field inside closed raw H16 lower
trapezius ambient reference, fixed boundary and true owner supports.
No movement, no newly assigned insertion."""
from pathlib import Path
import json,numpy as np,hashlib
D=Path('../grid1400');G=Path('../grid0200');tag='lower-localh8-base0200';seed='lower-smooth-ambient-a135-h16-rank00200';a=np.load(D/(seed+'.npz'));lo=np.array([48.,272.,48.]);n=np.array([9,9,7]);h=8.
nodes=np.indices(tuple(n)).reshape(3,-1).T*h+lo;hi=nodes.max(0)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(nodes,a['lo'],a['n'],16.);base=np.einsum('ij,ijk->ik',w,a['field'][j])
fixed=np.flatnonzero(((nodes==lo)|(nodes==hi)).any(1)|np.any(np.isin(j,a['pinTrunk'])&(w>0),axis=1));free=np.setdiff1d(np.arange(len(nodes)),fixed)
np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=base,referenceRotation=a['referenceRotation'],fixed=fixed,free=free,base=base,pinTrunk=fixed)
r=dict(seed=seed,tag=tag,patchLo=lo.tolist(),patchHi=hi.tolist(),fixedNodes=len(fixed),freeNodes=len(free),fieldSHA=hashlib.sha256(base.tobytes()).hexdigest(),releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(r,indent=2));print(r)
