"""Inspect exact immutable pinned tetrahedron feasibility; all-pinned changes cannot be repaired by free-vertex optimization. No clinical or motion claim."""
import json,numpy as np,hashlib
from pathlib import Path as P
D=P('recovery1229-0730');s=.00555
q=np.load(D/'teresMinor-source.npz');V=q['source'];p=np.load(D/'teresMinor-bindings.npz');O=p['origin'];I=p['insertion'];pin=O|I
rows=[]
def jac(X,E):return np.linalg.det(np.stack([X[E[:,i]]-X[E[:,0]]for i in [1,2,3]],axis=2))
for variant in ['boundary','volume20']:
 z=np.load(D/'tetra'/f'{variant}-tets.npz');X=z['nodesMm'];E=z['elements'].astype(int);B=z['tetBoundaryIndices'];idx=z['sourceBoundaryIndices'];assert np.max(abs(X[B]-V[idx]))<1e-8
 tags=np.zeros(len(X),int);tags[B[O[idx]]]=1;tags[B[I[idx]]]=2;allPin=(tags[E]>0).all(1);mixed=allPin&(tags[E]==1).any(1)&(tags[E]==2).any(1);orig=allPin&(tags[E]==1).all(1);ins=allPin&(tags[E]==2).all(1);d=jac(X,E);vol=abs(d)/6;assert d.min()!=0
 row={'variant':variant,'tetra':len(E),'allPinned':int(allPin.sum()),'mixedFixed':int(mixed.sum()),'allOrigin':int(orig.sum()),'allInsertion':int(ins.sum()),'rows':[]}
 for e in [0,45,90,101]:
  C=np.fromfile(D/f'{e}-teresMinor-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
  W=X.copy();W[B]=C[idx]
  J=jac(W,E)/d
  detail={'elev':e}
  for k,m in [('allFixed',allPin),('mixedFixed',mixed),('originOnly',orig),('insertionOnly',ins)]:
   sel=np.flatnonzero(m);j=J[m]
   detail[k]={'count':int(m.sum()),'nonpositive':int((j<=0).sum()),'outBand':int(((j<.95)|(j>1.05)).sum()),'min':float(j.min())if len(j)else None,'max':float(j.max())if len(j)else None,'badElements':sel[(j<.95)|(j>1.05)].tolist(),'volumeBadMm3':float(vol[sel[(j<.95)|(j>1.05)]].sum())}
  row['rows'].append(detail)
 rows.append(row);print(json.dumps({**row,'rows':[{k:({y:z for y,z in v.items()if y!='badElements'}if isinstance(v,dict)else v)for k,v in d.items()}for d in row['rows']]}),flush=True)
(D/'fixed-tetra-feasibility.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
