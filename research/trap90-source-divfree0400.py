"""Divergence-free compact source-local corrective flow, no invented pins.
Vector potential A(x)=phi(r)/2 (u × (x-c)); curl A is analytically
divergence-free. Fit coefficients to exact source-transport witnesses,
numerically integrate and independently audit folded discrete mesh.
No local material certification, continuous pose or clinical claim."""
from pathlib import Path
import json,numpy as np
from scipy.spatial import cKDTree
R=Path('research');s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
O=Path('/tmp/shoulder0400');X,Y0,F,C=reg['trap'];q0=np.load(O/'trap-edge-guarded-0.75-0400.npz');Y=Y0.copy();Y[q0['index']]=q0['position'].astype(float)/S;assert np.array_equal(Y[C],Y0[C])
q=np.load(O/'source-ray-targets0400.npz');ray=json.load(open(O/'source-ray0400.json'))['rows'];j=np.array([i for i,k in enumerate(q['row'])if ray[k]['bone']=='clavicle' and ray[k]['neutralFirstCrossMm']<=20]);tri=q['tri'][j];bary=q['bary'][j];T=q['target'][j];P=np.einsum('ij,ijk->ik',bary,Y[tri]);target=T-P
pinTree=cKDTree(Y[C]);pd=pinTree.query(P)[0];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
def vol(p):
 p=p-p.mean(0);return float(np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6)
vol0=vol(X)
def metric(v):
 e=N(v[E[:,1]]-v[E[:,0]])/L;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0
 return {'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'volumeRatio':vol(v)/vol0}
base=metric(Y);assert base['edgeBad']==base['areaBad']==0
def kernel(Q,c,r):
 x=Q-c;s=(x*x).sum(1)/r**2;w=np.maximum(1-s,0);phi=w**3;g=-6*w[:,None]**2*x/r**2;sc=(g*x).sum(1);return (phi+.5*sc)[:,None,None]*np.eye(3)[None]-.5*x[:,:,None]*g[:,None,:]
def velocity(Q,cen,rad,coef):
 v=np.zeros_like(Q)
 for c,r,u in zip(cen,rad,coef):
  # compact support; skip irrelevant points.
  x=Q-c;s=(x*x).sum(1)/r**2;ix=np.flatnonzero(s<1)
  if len(ix):
   xx=x[ix];w=1-s[ix];gg=-6*w[:,None]**2*xx/r**2;v[ix]+=(w**3+.5*(gg*xx).sum(1))[:,None]*u-.5*xx*(gg@u)[:,None]
 return v
def integrate(Q,cen,rad,coef,amp,steps):
 y=Q.copy();h=amp/steps
 for _ in range(steps):
  a=velocity(y,cen,rad,coef);b=velocity(y+h*a*.5,cen,rad,coef);c=velocity(y+h*b*.5,cen,rad,coef);d=velocity(y+h*c,cen,rad,coef);y+=h/6*(a+2*b+2*c+d)
 return y
def select(spacing):
 eligible=np.flatnonzero(pd>=2.5);sel=[int(eligible[np.argmax(pd[eligible])])]
 while True:
  d=np.min(N(P[eligible,None]-P[np.array(sel)][None]),axis=1);i=int(np.argmax(d))
  if d[i]<spacing:break
  sel.append(int(eligible[i]))
 return np.array(sel)
out={'scope':__doc__,'initialMedianMm':float(np.median(N(target))),'baseMetrics':base,'pinDistancesMm':np.quantile(pd,[0,.1,.5,.9,1]).tolist(),'rows':[],'releaseReady':False};best=None;bestFit=None
for spacing in [4.,6.]:
 sel=select(spacing);cen=P[sel];rad=np.minimum(pd[sel]*.9,12.);assert (rad>0).all()
 B=np.concatenate([kernel(P,c,r)for c,r in zip(cen,rad)],axis=2).reshape(3*len(P),-1)
 # Penalize coefficient at small support radius to discourage huge shear.
 for lam in [.05,.5,2.]:
  pen=np.repeat(1/rad**2,3);u=np.linalg.solve(B.T@B+np.diag(lam*pen),B.T@target.ravel()).reshape(-1,3)
  # Numerically check divergence away from exact support boundaries.
  h=.001;trace=np.zeros(len(P))
  for k in range(3):
   e=np.eye(3)[k]*h;trace+=(velocity(P+e,cen,rad,u)[:,k]-velocity(P-e,cen,rad,u)[:,k])/(2*h)
  assert float(N(velocity(Y[C],cen,rad,u)).max())==0
  active=np.flatnonzero(np.min(N(Y[:,None]-cen[None]) - rad[None],axis=1)<.01);assert not C[active].any()
  for amp in [.25,.5,.75,1.]:
   z=Y.copy();z[active]=integrate(Y[active],cen,rad,u,amp,12);z=(z*S).astype('<f4').astype(float)/S;assert np.array_equal(z[C],Y0[C])
   m=metric(z);rr=float(np.median(N(np.einsum('ij,ijk->ik',bary,z[tri])-T)));row={'spacingMm':spacing,'regularization':lam,'centerCount':len(cen),'minRadiusMm':float(rad.min()),'maxRadiusMm':float(rad.max()),'maxCoefMm':float(N(u).max()),'maxNumericalDivergence':float(abs(trace).max()),'active':len(active),'amplitude':amp,'targetMedianMm':rr,'maxMoveMm':float(N(z-Y).max()),'metrics':m};out['rows'].append(row)
   if m['edgeBad']==m['areaBad']==0 and .95<=m['volumeRatio']<=1.05 and (best is None or rr<best[0]):best=(rr,row,z,cen.copy(),rad.copy(),u.copy())
   if .95<=m['volumeRatio']<=1.05 and (bestFit is None or (m['edgeBad']+m['areaBad'],rr)<bestFit[0]):bestFit=((m['edgeBad']+m['areaBad'],rr),row,z,cen.copy(),rad.copy(),u.copy())
  print('fit',spacing,lam,'amp1',out['rows'][-1],flush=True)
chosen=[]
for tag,val in [('shape',best),('leastviol',bestFit)]:
 if val is None:continue
 _,row,z,cen,rad,u=val;ix=np.flatnonzero((z!=Y0).any(1));p=O/f'divfree-{tag}-0400.npz';np.savez_compressed(p,index=ix.astype('<u4'),position=(z[ix]*S).astype('<f4'),centers=cen,radii=rad,coeff=u);chosen.append({'tag':tag,'recipe':row,'file':p.name,'deltaSHA':H(p.read_bytes())})
out['chosen']=chosen;(O/'divfree0400.json').write_text(json.dumps(out,indent=2));print('chosen',json.dumps(chosen),flush=True)
