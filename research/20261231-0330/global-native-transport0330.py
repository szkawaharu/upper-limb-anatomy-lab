"""New original-refined topology alternative: positive cotangent/graph
Dirichlet source harmonic ownership field, exactly existing trunk/clavicle
owner masks, dual quaternion or linear rigid transport. No fan-lane singular
transverse width. Static source shape and volume diagnostics, not acceptance."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation
D=Path('work0330');A=D/'payload';O=D/'results';R=Path('/tmp/stock-trap0330');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3).astype(int);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');m=json.load(open(A/'trap-compare-manifest.json'));assert H(F.astype('<u4').tobytes())==m['facesSHA']and H(X.tobytes())==m['sourceRestSHA']and H(C.tobytes())==m['classesSHA']
N=lambda v:np.linalg.norm(v,axis=-1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);assert (le>0).all();T=X[F];ar=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]));assert (ar>0).all()
# assemble positive cotangent lumped edge weights from original native triangles.
def field(kind):
 if kind=='cot':
  v0=T[:,1]-T[:,0];v1=T[:,2]-T[:,0];v2=T[:,2]-T[:,1]
  # cot at each corner opposite the other two vertices
  cot=np.c_[np.sum(v0*v1,1),np.sum(-v0*v2,1),np.sum(v1*v2,1)]/ar[:,None]
  a=F[:,[1,2,0]].ravel();b=F[:,[2,0,1]].ravel();w=np.maximum(cot.ravel(),0)/2+1e-6
 elif kind=='graph':
  a,b=E.T;w=1/np.maximum(le,.03)
 else:raise ValueError
 G=coo_matrix((np.r_[w,w],(np.r_[a,b],np.r_[b,a])),shape=(len(X),len(X))).tocsr();d=np.asarray(G.sum(1)).ravel();L=diags(d)-G;isolated=d==0;assert not np.any(np.isin(F,np.flatnonzero(isolated)))
 fix=(C!=0)|isolated;free=np.flatnonzero(~fix);w0=np.zeros(len(X));w0[C==2]=1;rhs=-L[free][:,fix]@w0[fix];w0[free]=spsolve(L[free][:,free].tocsc(),rhs)
 assert np.isfinite(w0).all()and w0.min()>=-1e-8 and w0.max()<=1+1e-8;w0=np.clip(w0,0,1);assert np.all(w0[C==1]==0)and np.all(w0[C==2]==1)
 res=float(np.max(np.abs((L@w0)[free]),initial=0));return w0,dict(kind=kind,free=int((~fix).sum()),fixedTrunk=int((C==1).sum()),fixedClavicle=int((C==2).sum()),unused=int(isolated.sum()),harmonicResidual=res,weightRange=[float(w0.min()),float(w0.max())],weightSHA=H(w0.astype('<f8').tobytes()))
def qmul(a,b):
 a=np.broadcast_to(a,np.broadcast_shapes(np.shape(a),np.shape(b)));b=np.broadcast_to(b,np.shape(a));return np.concatenate([a[...,:3]*b[...,3:]+b[...,:3]*a[...,3:]+np.cross(a[...,:3],b[...,:3]),a[...,3:]*b[...,3:]-np.sum(a[...,:3]*b[...,:3],axis=-1,keepdims=True)],axis=-1)
def conj(q):return q*np.array([-1,-1,-1,1])
def deform(w,rig,mode):
 q=np.array(rig['q'],float);q/=np.linalg.norm(q)
 if q[3]<0:q*=-1
 rot=Rotation.from_quat(q);t=np.array(rig['p'])/S-rot.apply(np.array(rig['rest'])/S);P=rot.apply(X)+t
 if mode=='linear':return X+(P-X)*w[:,None]
 real=(1-w[:,None])*np.array([0.,0.,0.,1.])+w[:,None]*q;dual=w[:,None]*.5*qmul(np.r_[t,0.],q);l=N(real);real/=l[:,None];dual/=l[:,None];dual-=real*np.sum(real*dual,axis=1)[:,None];p=2*qmul(dual,conj(real))[:,:3]
 return Rotation.from_quat(real).apply(X)+p
def vol(V):
 t=V[F];cc=V[np.unique(F)].mean(0);t=t-cc;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
v0=vol(X)
def metrics(V):
 T=V[F];e=N(V[E[:,1]]-V[E[:,0]])/le;a=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]))/ar
 return {'edges':len(e),'areas':len(a),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'signedShellVolumeRatio':vol(V)/v0}
out={'scope':__doc__,'sourceFacesSHA':m['facesSHA'],'sourceRestSHA':m['sourceRestSHA'],'fields':[],'rows':[],'releaseReady':False}
for k in ('cot','graph'):
 w,desc=field(k);out['fields'].append(desc);w.astype('<f8').tofile(O/f'native-{k}-weights0330.f64');print('FIELD',desc,flush=True)
 for a in (0,30,60,90):
  rig=m['rig'][str(a)]['clavicle']
  for mode in ('linear','dqs'):
   V=deform(w,rig,mode);P=(V*S).astype('<f4');pinErr=None
   if a in (30,60):
    ref=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3);pinErr=float(N(P[C!=0].astype(float)-ref[C!=0].astype(float)).max()/S);P[C!=0]=ref[C!=0];assert np.array_equal(P[C!=0],ref[C!=0]);V=P.astype(float)/S
   else:V=P.astype(float)/S
   f=O/f'native-{k}-{mode}-{a}.f32';P.tofile(f);row={'kind':k,'mode':mode,'angle':a,'sha':H(P.tobytes()),'pinMaxBeforeOverwriteMm':pinErr,'pinsExactHistoricalAt30or60':a in (30,60),'metrics':metrics(V)}
   out['rows'].append(row);print(k,mode,a,row['metrics'],pinErr,flush=True)
( O/'global-transport0330.json').write_text(json.dumps(out,indent=2))
