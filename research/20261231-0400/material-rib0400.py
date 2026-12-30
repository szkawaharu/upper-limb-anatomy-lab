"""Numerical material Jacobian and inverse check of previous high-angle
analytic flow plus new compact curl rib corrections. Includes original
closed upper-trap interior source points. No actual-angle continuum or
clinical material qualification."""
from pathlib import Path
import numpy as np,json
src=Path('work0330/material-map0330.py').read_text();exec(compile(src[:src.index('rows=[]')],'previous map','exec'))
O2=Path('work0400/results');recs=[json.load(open(O2/f'{k}-135.json'))for k in ('ribcurl-12-4','ribcurl-cut-12-4')]
def extra(Z,n,records,reverse=False,roundEach=False):
 Z=Z.copy()
 for rr in (records[::-1]if reverse else records):
  cc=np.array(rr['centerMm']);rad=np.array(rr['radiiMm']);co=[np.array(x['coefficients']).reshape(-1,3)for x in rr['history']]
  for coeff in (co[::-1]if reverse else co):
   def vel(y,_):
    oo=np.zeros_like(y)
    for c,r,a in zip(cc,rad,coeff):
     if N(a)<1e-12:continue
     p=y-c;L=N(p);inner=.2*r;u=np.clip((L-inner)/(r-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-inner);g=np.divide(p,L[:,None],out=np.zeros_like(p),where=L[:,None]>0)*dw[:,None]
     oo+=w[:,None]*a+.5*(np.sum(g*p,1)[:,None]*a-p*(g@a)[:,None])
    return oo
   Z=rk(Z,n,lambda t:None,vel,1 if reverse else 0,0 if reverse else 1)
   if roundEach:Z=(Z*S).astype('<f4').astype(float)/S
 return Z
# Source replay of additional correction buffers starting from verified
# previous exact F32 surface. Continuous material test uses no roundoff.
prev=np.fromfile(O/'local-curl-0.8-135.f32','<f4').reshape(-1,3).astype(float)/S
Y=extra(prev,12,recs,roundEach=True);Z=np.fromfile(O2/'ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);Z1=(Y*S).astype('<f4');print('REPLAY',N(Z1.astype(float)-Z.astype(float)).max()/S,int(np.any(Z!=Z1,1).sum()),flush=True)
# Include source locations corresponding to original targeted rib vertices
# (surface points only) in addition to previous 1212 samples.
rib=json.load(open(O/'high-rib0330.json'));idx=np.unique(np.concatenate([r['badVertexIDs']for r in rib['rows']]));points=np.concatenate([points,X[idx[::4]]])
def ff(z,n,reverse=False):return full(extra(z,n,recs,True),135,'high',n,True)if reverse else extra(full(z,135,'high',n),n,recs)
x=ff(points,24);y=ff(points,48);back=ff(y,48,True);J=[];h=.002
for j in range(3):
 dz=np.zeros(3);dz[j]=h;J.append((ff(points+dz,48)-ff(points-dz,48))/(2*h))
J=np.stack(J,axis=-1);det=np.linalg.det(J);sv=np.linalg.svd(J,compute_uv=False);rr={'scope':__doc__,'samples':len(points),'interiorSamples':len(Q),'additionalTargetSurfaceSamples':len(idx[::4]),'replayMaxMm':float(N(Z1.astype(float)-Z.astype(float)).max()/S),'replayChangedVertices':int(np.any(Z!=Z1,1).sum()),'RK24vs48MaxMm':float(N(y-x).max()),'return48MaxMm':float(N(back-points).max()),'detRange':[float(det.min()),float(det.max())],'detMaxDeviation':float(np.abs(det-1).max()),'detOutside0.5to2':int(((det<.5)|(det>2)).sum()),'singularValueRange':[float(sv.min()),float(sv.max())],'releaseReady':False};(O2/'material-rib0400.json').write_text(json.dumps(rr,indent=2));print(rr,flush=True)
