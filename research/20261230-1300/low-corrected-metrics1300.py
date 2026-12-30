"""Actual compact F32 surface precision diagnostics; exact partition
retains topology, but rounded tiny children are not waived."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../../work1300/low025corrected');q=np.load(D/'compact-common-partition1200.npz');F=q['faces'];P=q['parent'];used=q['used'];S=.00555;N=lambda a:np.linalg.norm(a,axis=-1)
rows=[]
for mode in ['fixed','slide']:
 r=np.load(D/f'conforming-common-{mode}1200-diagnostic.npz');X=r['source64'][used];Y=r['mapped64'][used];U=r['sourceRound'][used].astype(float)/S;V=np.fromfile(D/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3).astype(float)/S
 a=X[F];b=V[F];u=U[F];y=Y[F]
 def ar(z):return N(np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]))
 sa=ar(a);sr=ar(u);ya=ar(y);vr=ar(b);bad=(vr==0)&(sa>0);aratio=np.divide(vr,sa,out=np.ones_like(vr),where=sa>0);E0=N(a-a[:,[1,2,0]]);E1=N(b-b[:,[1,2,0]]);er=np.divide(E1,E0,out=np.ones_like(E1),where=E0>0)
 b0=a[:,1]-a[:,0];c=a[:,2]-a[:,0];l=N(b0);d=np.divide(np.sum(b0*c,1),l,out=np.zeros_like(l),where=l>0);h=np.divide(sa,l,out=np.zeros_like(l),where=l>0);valid=(l>0)&(h>0);aa=b[valid];J=np.stack([(aa[:,1]-aa[:,0])/l[valid,None],(aa[:,2]-aa[:,0]-d[valid,None]*(aa[:,1]-aa[:,0])/l[valid,None])/h[valid,None]],2);z=np.linalg.svd(J,compute_uv=False)
 r={'mode':mode,'sourceRoundedDegenerateChildren':int(((sr==0)&(sa>0)).sum()),'poseRoundedDegenerateChildren':int(bad.sum()),'largestDegenerateSourceAreaMm2':float((sa[bad]/2).max(initial=0)),'largestDegenerateSourceEdgeMm':float(E0[bad].max(initial=0)),'totalDegenerateSourceAreaMm2':float((sa[bad]/2).sum()),'sourceTotalAreaMm2':float(sa.sum()/2),'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((aratio<.5)|(aratio>2)).sum()),'directionViolations':int(((z[:,0]>2)|(z[:,1]<.5)).sum()),'exactMapped64AreaRatioQuantiles':np.quantile(np.divide(ya,sa,out=np.ones_like(ya),where=sa>0),[0,.01,.5,.99,1]).tolist(),'positionSHA':hashlib.sha256(np.fromfile(D/f'compact-common-{mode}1200.f32','<f4').tobytes()).hexdigest(),'releaseReady':False};rows.append(r);print(r,flush=True)
(D/'compact-common-metrics1200.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2))
