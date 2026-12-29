"""Smooth time-coherent local correction of four known failing faces.
Fixed attachment classes and exact 90-degree endpoint preserved. The same
constant local correction is tapered at final knots, and optimized jointly
over all 385 native/quarter poses including adjacent edges/faces.
No release/contact qualification."""
import hashlib,json,numpy as np,time
from pathlib import Path
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation
from scipy.sparse import csr_matrix
S=.00555; N=lambda v:np.linalg.norm(v,axis=-1)
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz')
old=Path('../stage/research/20261230-0530/ramp87-90-absolute-lattice0530.npz')
assert hashlib.file_digest(open(old,'rb'),'sha256').hexdigest()=='37cfee7946078c1f2db109f6a93c2baff9fd2276b654ef1774f2e93f90e575b6'
o=np.load(old);A=o['angles'];idx=o['index'];X=p['rest'];F=p['sourceFaces'];C=p['classes'];B=p['nodesWorldFloat32'];Z=B.copy();Z[:,idx]=o['position']
R={round(r['elev']*128):r['bones']for r in json.load(open('/tmp/rig1280530.json'))['rows']}
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
tt=np.arange(385);af=87+tt/128;ka=np.minimum(tt//4,95);u=(tt-ka*4)/4
# Raised-cosine final taper sampled at native knots; actual interpolation linear.
g=np.clip((90-A)/.125,0,1);env=.5-.5*np.cos(np.pi*g);ev=(1-u)*env[ka]+u*env[ka+1]
groups=[[29968],[11527],[88052,88053]]
allEdited=set();receipt=[]
for group in groups:
 seed=np.unique(F[group]);near=np.unique(E[np.isin(E,seed).any(1)]);ix=near[C[near]==0]
 ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));vv=np.unique(np.r_[E[ei].ravel(),F[fi].ravel()]);fl=np.searchsorted(vv,F[fi]);el=np.searchsorted(vv,E[ei]);local=np.searchsorted(vv,ix);mv=np.full(len(vv),-1,int);mv[local]=np.arange(len(ix));nd=3*len(ix)
 # All poses of this local one-ring geometry, including exact analytic pins.
 v=((1-u[:,None,None])*Z[ka[:,None],vv[None,:]].astype(float)+u[:,None,None]*Z[(ka+1)[:,None],vv[None,:]].astype(float))/S
 v[:,C[vv]==1]=X[vv[C[vv]==1]]
 if (C[vv]==2).any():
  for m,ang in enumerate(af):
   r=R[round(ang*128)]['clavicle'];v[m,C[vv]==2]=Rotation.from_quat(r['q']).apply(X[vv[C[vv]==2]]-np.array(r['rest'])/S)+np.array(r['p'])/S
 ne=len(el);nf=len(fl);nt=len(af);LL=L[ei];AR=AA[fi];# per time joint bounds
 le=np.broadcast_to(.5+.0003*ev[:,None],(nt,ne));he=np.broadcast_to(2-.0003*ev[:,None],(nt,ne))
 la=np.broadcast_to(.5+.0003*ev[:,None],(nt,nf)).copy();ha=np.broadcast_to(2-.0003*ev[:,None],(nt,nf)).copy()
 for f in group:
  j=np.searchsorted(fi,f);assert fi[j]==f
  if f==29968:ha[:,j]=2-.005*ev
  elif f==11527:la[:,j]=.5+.005*ev
  else:la[:,j]=.5+.02*ev
 def fn(d):
  z=v.copy();z[:,local]+=ev[:,None,None]*d.reshape(1,-1,3)
  w=z[:,el[:,1]]-z[:,el[:,0]];ln=N(w);er=ln/LL
  a,b,c=z[:,fl].transpose(2,0,1,3);ab=b-a;ac=c-a;cr=np.cross(ab,ac);ar=N(cr)/AR
  return w,ln,er,ab,ac,cr,ar
 def residual(d):
  w,ln,er,ab,ac,cr,ar=fn(d)
  return np.r_[(np.minimum(er-le,0)+np.maximum(er-he,0)).ravel(),(np.minimum(ar-la,0)+np.maximum(ar-ha,0)).ravel(),d*.002]
 def jac(d):
  w,ln,er,ab,ac,cr,ar=fn(d)
  ge=w/np.maximum(ln[:,:,None],1e-24)/LL[None,:,None];ge*=((er<le)|(er>he))[:,:,None];n=cr/np.maximum(N(cr)[:,:,None],1e-24);gb=np.cross(ac,n)/AR[None,:,None];gc=np.cross(n,ab)/AR[None,:,None];ga=-gb-gc;ws=((ar<la)|(ar>ha))[:,:,None];parts=[]
  for arids,grad,off,nc in [(el[:,0],-ge,0,ne),(el[:,1],ge,0,ne),(fl[:,0],ga*ws,nt*ne,nf),(fl[:,1],gb*ws,nt*ne,nf),(fl[:,2],gc*ws,nt*ne,nf)]:
   ok=mv[arids]>=0;jj=np.flatnonzero(ok);nq=len(jj);r=np.arange(nt)[:,None]*nc+jj[None,:]+off;cc=mv[arids[ok],None]*3+np.arange(3)[None,:];gg=grad[:,ok,:]*ev[:,None,None];parts.append((np.repeat(r.ravel(),3),np.tile(cc.ravel(),nt),gg.ravel()))
  off=nt*(ne+nf);parts.append((off+np.arange(nd),np.arange(nd),np.full(nd,.002)))
  rs,cs,vs=map(np.concatenate,zip(*parts));return csr_matrix((vs,(rs,cs)),shape=(off+nd,nd))
 orig=residual(np.zeros(nd));start=time.monotonic()
 opt=least_squares(residual,np.zeros(nd),jac=jac,bounds=(-.05,.05),max_nfev=150,gtol=1e-9,ftol=1e-10,xtol=1e-10)
 d=opt.x.reshape(-1,3);Z[:,ix]=((Z[:,ix].astype(float)/S+env[:,None,None]*d)*S).astype('<f4')
 # Record actual affected node deltas; endpoint remains exact.
 assert np.array_equal(Z[-1],B[-1]) if np.array_equal(o['position'][-1],B[-1,idx])else np.array_equal(Z[-1,idx],o['position'][-1])
 allEdited.update(ix.tolist())
 res={'faces':group,'support':ix.tolist(),'maxDeltaMm':float(N(d).max()),'initialCost':float(np.linalg.norm(orig)),'finalCost':float(np.linalg.norm(opt.fun)),'nfev':opt.nfev,'seconds':time.monotonic()-start};receipt.append(res);print(res,flush=True)
# Ensure fixed pins unchanged and endpoint exactly equals original candidate.
prior=B.copy();prior[:,idx]=o['position'];assert np.array_equal(Z[:,C!=0],prior[:,C!=0]);assert np.array_equal(Z[-1],prior[-1])
union=np.unique(np.r_[idx,list(allEdited)]);D=Path('../../work0600/stage/research/20261230-0600');out=D/'ramp87-90-absolute-time0600.npz'
np.savez_compressed(out,index=union,angles=A,position=Z[:,union],sourceSHA=str(o['sourceSHA']))
r={'scope':__doc__,'baseSHA':hashlib.file_digest(open(old,'rb'),'sha256').hexdigest(),'candidateSHA':hashlib.file_digest(open(out,'rb'),'sha256').hexdigest(),'supportNodes':len(allEdited),'groups':receipt,'maxTotalDeltaMm':float(N((Z.astype(float)-prior.astype(float))/S).max()),'releaseReady':False}
(D/'repair-absolute-time0600.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='groups'},flush=True)
