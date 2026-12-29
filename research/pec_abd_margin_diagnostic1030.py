"""Independent stopped raw abdominal material diagnostic, same numerical parameter.
Positive-volume path only, not physical motion or accepted geometry."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation,Slerp
from determinant_guard0930 import determinant_coefficients,positive_segment,optimize_guarded,EPS
D=P('/tmp/v077-1030');q=np.load(D/'pec/v60PecAbd/source-raw-and-lift.npz');t=np.load(D/'pec/v60PecAbd/component0-exact-tets.npz');cp=np.load(D/'pecvol/checkpoint.npz')
V=q['positionsMm'];F=q['faces'];W=t['nodesMm'];E=t['elements'];I=t['boundaryIndices'];wt=t['restVolume'];weights=q['weights'];pin=q['rawFixed0']|q['rawFixed1'];X0=cp['nodesMm'];a=float(cp['a']);assert np.array_equal(cp['elements'],E)and np.array_equal(cp['sourceBoundaryIndices'],I)
P0=I[pin];free=np.setdiff1d(np.arange(len(W)),P0)
def norm(z):return np.linalg.norm(z,axis=-1)
def tensor(X):return np.stack([X[E[:,i]]-X[E[:,0]]for i in [1,2,3]],axis=2)
inv=np.linalg.inv(tensor(W))
def deform(X):return tensor(X)@inv
B=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=wt[:,None,None]*np.einsum('nik,njk->nij',B,B);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
mass=np.zeros(len(W));np.add.at(mass,E.ravel(),np.repeat(wt/4,4));soft=.015*mass;Hf=splu((K[free][:,free]+diags(np.maximum(soft[free],1e-8))).tocsc());Kp=K[free][:,P0]
r=json.load(open(D/'gap/receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555;qH=fr['prep']['bones']['humerus'];rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],qH['q']]));p0=np.array(qH['rest'])/s;p1=np.array(qH['p'])/s
def rig(a):return rot([a])[0],p0+a*(p1-p0)
def pinTarget(a):
 Q,p=rig(a);return Q.apply(W[P0]-p0)+p
def qmul(a,b):
 a=np.asarray(a);b=np.asarray(b);v=np.cross(a[...,:3],b[...,:3])+a[...,:3]*b[...,3,None]+b[...,:3]*a[...,3,None];w=a[...,3]*b[...,3]-(a[...,:3]*b[...,:3]).sum(-1);return np.concatenate((v,w[...,None]),axis=-1)
def target(a):
 Q,p=rig(a);qr=Q.as_quat();qr=qr if qr[3]>=0 else -qr;tr=p-Q.apply(p0);dual=.5*qmul(np.r_[tr,0.],qr);w=weights**2;q=(1-w[:,None])*np.array([0,0,0,1])+w[:,None]*qr;d=w[:,None]*dual;n=np.linalg.norm(q,axis=1);q/=n[:,None];d/=n[:,None];c=q.copy();c[:,:3]*=-1;X=W.copy();X[I]=Rotation.from_quat(q).apply(V)+2*qmul(d,c)[:,:3];X[P0]=pinTarget(a);return X
assert np.array_equal(X0[P0],pinTarget(a))
def predictors(X):
 rows=[]
 for step in [.001,.002,.005,.01,.02]:
  end=a+step;dp=pinTarget(end)-X[P0];delta=target(end)-target(a);harm=Hf.solve(-Kp@dp);guide=Hf.solve(-Kp@dp+soft[free,None]*delta[free]);opts={'harmonic':harm,'softGuided':guide,'directTargetDelta':delta[free],**{f'mix{i}':harm*(1-i)+delta[free]*i for i in [.25,.5,.75]}}
  for k,d in opts.items():
   Y=X.copy();Y[free]+=d;Y[P0]=pinTarget(end);J=np.linalg.det(deform(Y));cert=positive_segment(determinant_coefficients(deform(X),deform(Y-X)),1.)
   rows.append({'step':step,'method':k,'endMinJ':float(J.min()),'negative':int((J<=0).sum()),'certified':bool(cert)})
 return rows
J0=np.linalg.det(deform(X0));low=J0<.2;A=deform(X0);C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);z=np.einsum('tij,tkj->tki',C[low],B[low]);diag=np.zeros(len(X0));np.add.at(diag,E[low].ravel(),(z*z).sum(2).ravel());pre=np.sqrt(diag[free]+.05);margin=.08;lam=.05
def fun(u):
 Y=X0.copy();Y[free]+=u.reshape(-1,3)/pre[:,None];A=deform(Y);j=np.linalg.det(A);assert (j>EPS).all();gap=np.maximum(margin-j,0.);take=gap>0;dev=Y-X0;val=.5*float(gap@gap)+.5*lam*float((dev*dev).sum());g=lam*dev
 if take.any():
  Z=A[take];co=np.stack([np.cross(Z[:,:,1],Z[:,:,2]),np.cross(Z[:,:,2],Z[:,:,0]),np.cross(Z[:,:,0],Z[:,:,1])],axis=2);tmp=np.einsum('tij,tkj->tki',co,B[take])*(-gap[take])[:,None,None];np.add.at(g,E[take].ravel(),tmp.reshape(-1,3))
 return val,(g[free]/pre[:,None]).ravel()
res=optimize_guarded(fun,X0,free,pre,deform,maxiter=35,gtol=1e-6)
Y=X0.copy();Y[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(Y[P0],X0[P0]);J1=np.linalg.det(deform(Y))
def summary(X,J):
 A=X[I][F];a0=norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]));a1=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));r=a1/np.maximum(a0,1e-30)
 return {'minJ':float(J.min()),'bandOut':int(((J<.5)|(J>2)).sum()),'areaBad':int(((r<.5)|(r>2)).sum()),'belowPoint05':int((J<.05).sum())}
before=predictors(X0);after=predictors(Y)
result={'scope':__doc__,'a':a,'before':summary(X0,J0),'after':summary(Y,J1),'maxMoveMm':float(norm(Y-X0).max()),'pinExact':True,'iterations':res.nit,'pathMinJ':res.minAcceptedDet,'predictorsBefore':before,'predictorsAfter':after,'acceptedGeometry':False}
(D/'pecvol-margin-diagnostic.json').write_text(json.dumps(result,indent=2));np.savez_compressed(D/'pecvol-margin-diagnostic.npz',nodesMm=Y,a=a,elements=E,sourceBoundaryIndices=I)
print(json.dumps({**{k:v for k,v in result.items()if not k.startswith('predictors')},'acceptedBefore':[r for r in before if r['certified']],'acceptedAfter':[r for r in after if r['certified']]}))
