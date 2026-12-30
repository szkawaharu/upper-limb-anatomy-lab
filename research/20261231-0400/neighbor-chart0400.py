"""Smooth spatial weight-field research candidates for neighboring atlas
muscles. Fit to unchanged original stock source weights; exact 0/1 owner
constraints on source samples are retained and never inferred elsewhere.
Polynomial is an alternative deformation field, not attachment evidence or
a release replacement. Stock nonmanifold shells; shape/contact only."""
from pathlib import Path
import itertools,json,hashlib
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize, LinearConstraint
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');N=lambda a:np.linalg.norm(a,axis=-1);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
rig=json.load(open(D/'payload/trap-compare-manifest.json'))['rig'];rows=[];fits=[]
for k in ('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator'):
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4').astype(float);pin=(w==0)|(w==1);center=X.mean(0);scale=X.std(0);x=(X-center)/scale
 E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);l=N(X[E[:,1]]-X[E[:,0]]);ar=lambda z:N(np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]]));ar0=ar(X)
 for deg in (2,3,4):
  terms=np.array([e for e in itertools.product(range(deg+1),repeat=3)if sum(e)<=deg]);A=np.prod(x[:,None,:]**terms[None],axis=2)
  reg=1e-5*np.maximum(terms.sum(1),1)**4
  def val(c):
   raw=A@c;t=np.clip(raw,0,1);err=t-w;return np.mean(err*err)+np.sum(reg*c*c),2*(A.T@(err*((raw>0)&(raw<1))))/len(A)+2*reg*c
  init=np.linalg.lstsq(A,w,rcond=None)[0]
  cons=[]
  if pin.any():
   lo=np.where(w[pin]==0,-np.inf,1.000001);hi=np.where(w[pin]==0,-.000001,np.inf);cons=[LinearConstraint(A[pin],lo,hi)]
  res=minimize(val,init,jac=True,constraints=cons,method='SLSQP',options={'maxiter':120,'ftol':1e-11});raw=A@res.x;t=np.clip(raw,0,1);pe=float(np.max(np.abs(t[pin]-w[pin]),initial=0));assert pe==0,(k,deg,res.message,pe)
  fit={'muscle':k,'degree':deg,'status':str(res.message),'rmse':float(np.sqrt(np.mean((t-w)**2))),'maxAbsWeightDelta':float(np.abs(t-w).max()),'weightDeltaAtEndpoints':pe,'pinCount':int(pin.sum()),'sourceCenterMm':center.tolist(),'sourceScaleMm':scale.tolist(),'terms':terms.tolist(),'coef':res.x.tolist(),'newClamped0':int(((w!=0)&(t==0)).sum()),'newClamped1':int(((w!=1)&(t==1)).sum())};fits.append(fit);print('FIT',k,deg,fit['rmse'],fit['maxAbsWeightDelta'],fit['newClamped0'],fit['newClamped1'],flush=True)
  for a in (0,30,60,90):
   b=rig[str(a)]['scapula'];rot=Rotation.from_quat(b['q']);p=np.array(b['p'])/S;r=np.array(b['rest'])/S;V=rot.apply(X-r)+p;Q=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3);rw=Rotation.from_rotvec(t[:,None]*rot.as_rotvec())
   for mode,Y in [('linear',(1-t[:,None])*X+t[:,None]*V),('anchorrot',rw.apply(X-r)+r+t[:,None]*(p-r))]:
    P=(Y*S).astype('<f4');assert np.array_equal(P[pin],Q[pin]),(k,deg,a,mode,N(P[pin]-Q[pin]).max(initial=0));Y=P.astype(float)/S;e=N(Y[E[:,1]]-Y[E[:,0]])/l;ar1=ar(Y)/ar0
    row={'muscle':k,'degree':deg,'angle':a,'mode':mode,'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((ar1<.5)|(ar1>2)).sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(ar1.min()),float(ar1.max())],'maxMoveFromStockMm':float(N(Y-Q.astype(float)/S).max()),'pinsExact':True,'candidateSHA':H(P.tobytes())};rows.append(row);P.tofile(O/f'{k}-chart{deg}-{mode}-{a}.f32');print(k,deg,a,mode,row['edgeBad'],row['areaBad'],flush=True)
(O/'neighbor-chart0400.json').write_text(json.dumps({'scope':__doc__,'fits':fits,'rows':rows,'releaseReady':False},indent=2))
