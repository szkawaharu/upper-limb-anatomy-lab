"""Independent numerical integration/determinant sanity for the analytic
compact divergence-free shoulder flow, before discrete shape repair.
Curl field has mathematical zero divergence away from C² support boundary;
no claim of volume-preserving post-repair mesh or clinical validation."""
from pathlib import Path
import json,numpy as np
s=Path('research/trap90-source-divfree0400.py').read_text();exec(compile(s[:s.index("out={'scope'")],'divfree helper','exec'))
sel=select(4.);cen=P[sel];rad=np.minimum(pd[sel]*.9,12.);B=np.concatenate([kernel(P,c,r)for c,r in zip(cen,rad)],axis=2).reshape(3*len(P),-1);u=np.linalg.solve(B.T@B+np.diag(.05*np.repeat(1/rad**2,3)),B.T@target.ravel()).reshape(-1,3)
near=np.flatnonzero(np.min(N(Y[:,None]-cen[None])-rad[None],axis=1)<0);assert not C[near].any()
rng=np.random.default_rng(4010);ids=rng.choice(near,500,replace=False);random=rng.normal(size=(500,3));random/=N(random)[:,None];i=rng.integers(0,len(cen),500);random=cen[i]+random*rad[i,None]*rng.random(500)[:,None]**(1/3)
Q=np.concatenate([Y[ids],P,random]);assert len(Q)==1052
rows=[]
for amp in [.5,.75,1.]:
 z12=integrate(Q,cen,rad,u,amp,12);z24=integrate(Q,cen,rad,u,amp,24);z48=integrate(Q,cen,rad,u,amp,48);back=integrate(z48,cen,rad,u,-amp,48)
 row={'amplitude':amp,'samples':len(Q),'max12vs24Mm':float(N(z12-z24).max()),'max24vs48Mm':float(N(z24-z48).max()),'maxInverseErrorMm':float(N(back-Q).max()),'determinants':[]}
 for h in [.01,.002]:
  J=np.empty((len(Q),3,3))
  for k in range(3):
   e=np.eye(3)[k]*h;J[:,:,k]=(integrate(Q+e,cen,rad,u,amp,24)-integrate(Q-e,cen,rad,u,amp,24))/(2*h)
  det=np.linalg.det(J);row['determinants'].append({'finiteDifferenceStepMm':h,'min':float(det.min()),'max':float(det.max()),'maxDeviation':float(abs(det-1).max())})
 rows.append(row);print(json.dumps(row),flush=True)
result={'scope':__doc__,'centerCount':len(cen),'minRadiusMm':float(rad.min()),'maxRadiusMm':float(rad.max()),'fixedPins':int(C.sum()),'fixedVelocityMax':float(N(velocity(Y[C],cen,rad,u)).max()),'rows':rows,'releaseReady':False};(O/'flow-numerical0400.json').write_text(json.dumps(result,indent=2))
