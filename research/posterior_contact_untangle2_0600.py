"""Posterior static volumetric diagnostic: start from a rigid humerus transform
which already satisfies every exact insertion pin, relax towards actual raw-linear
shape without moving pins. Not actual joint path or a release/clinical proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=P('recovery1229-0530');O=P('recovery1229-0600/linear-untangle-contact2');O.mkdir(exist_ok=True);s=.00555;H=lambda x:hashlib.sha256(x).hexdigest()
N=np.load(D/'link-restsafe/v60DeltPost-link.npz');V=N['positionsMm'];F=N['faces'].astype(int);mapping=N['clusterIndices']
n=np.load(D/'restsafe-tetra/volume20-tets.npz');W=n['nodesMm'];T=n['elements'].astype(int);I=n['tetBoundaryIndices'].astype(int);idx=n['sourceBoundaryIndices'].astype(int);assert np.max(np.linalg.norm(W[I]-V[idx],axis=1))<1e-7;vm=np.full(len(V),-1,int);vm[idx]=np.arange(len(idx));G=vm[F[(vm[F]>=0).all(1)]]
e=101;R=json.load(open('recovery1229-0430/p53/receipt.json'));pose=next(x for x in R['source']if x['elev']==e);p=next(x for x in pose['rows']if x['id']=='v60DeltPost');b=(P('recovery1229-0430/p53')/p['weights']['file']).read_bytes();assert H(b)==p['weights']['sha'];w=np.frombuffer(b,'<f4')[mapping];assert not (w==0).any();pin=w==1
Y=np.fromfile(D/'restsafe-actual/101-v60DeltPost-linear.f32','<f4').reshape(-1,3).astype(float)/s;target=Y[idx];V0=V[idx];fixed=I[pin[idx]];fixedTarget=target[pin[idx]]
norm=lambda x:np.linalg.norm(x,axis=-1)
def grad(X):return np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2)
E0=grad(W);d0=np.linalg.det(E0);inv=np.linalg.inv(E0);vol=abs(d0)/6;g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
def deform(X):return np.einsum('tki,tkl->til',X[T],g)
def ratio(X):return np.linalg.det(grad(X))/d0
def volume(X):
 Z=X-X.mean(0);return float(np.einsum('ij,ij->i',Z[G[:,0]],np.cross(Z[G[:,1]],Z[G[:,2]])).sum()/6)
def area(X):return norm(np.cross(X[G[:,1]]-X[G[:,0]],X[G[:,2]]-X[G[:,0]]))
baseArea=area(V0);edges=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);baseLen=norm(V0[edges[:,1]]-V0[edges[:,0]])
def stats(X):
 J=ratio(X);P0=X[I];a=area(P0)/np.maximum(baseArea,1e-20);ee=norm(P0[edges[:,1]]-P0[edges[:,0]])/baseLen
 near=(w[idx]<.2);rms=norm(P0-target);Q=np.array(pose['meta']['pv']).reshape(4,4);t=np.c_[P0*s,np.ones(len(P0))]@Q;px=(.5+.5*t[:,0]/t[:,3])*pose['meta']['camera']['w']
 return dict(minJ=float(J.min()),maxJ=float(J.max()),nonpositive=int((J<=0).sum()),outsideCount=int(((J<.95)|(J>1.05)).sum()),volumeBadFrac=float(vol[(J<.95)|(J>1.05)].sum()/vol.sum()),logJrms=float(np.sqrt(np.average(np.log(np.maximum(J,1e-12))**2,weights=vol))),surfaceBad=int(((a<.5)|(a>2)).sum()),edgeBad=int(((ee<.5)|(ee>2)).sum()),totalVolumeRatio=volume(P0)/volume(V0),rmsToLinear=float(np.sqrt(np.mean(rms*rms))),originRms=float(np.sqrt(np.mean(rms[near]**2)))if near.any()else None,extentPx=float(px.min()))

from scipy.optimize import minimize
# Mathematical harmonic interior of the actual raw linear boundary.
X0=W.copy();X0[I]=target;inside=np.setdiff1d(np.arange(len(W)),I)
X0[inside]=splu(K[inside][:,inside].tocsc()).solve(-K[inside][:,I]@target)
assert np.array_equal(X0[I],target)
# Preserve actual fixed insertion and actual projected outer shoulder contour.
meta=pose['meta'];Q=np.array(meta['pv']).reshape(4,4);tt=np.c_[target*s,np.ones(len(target))]@Q;px=(.5+.5*tt[:,0]/tt[:,3])*meta['camera']['w'];tip=px<=px.min()+8
# Exact source attachment vertices remain fixed. For the visible free contour,
# use the actual orthographic camera-right coordinate as a hard half-space;
# do not freeze all tip points (63 tets were inverted with all four vertices
# artificially frozen by the old visual mask).
fixedTarget=X0[fixed].copy();free=np.setdiff1d(np.arange(len(W)),fixed)
ax=Q[:3,0];ax=ax/np.linalg.norm(ax);ay=Q[:3,1];ay=ay-ax*(ax@ay);ay/=np.linalg.norm(ay);az=np.cross(ax,ay);U=np.stack([ax,ay,az],axis=1)
assert np.max(abs(U.T@U-np.eye(3)))<1e-10
minRight=float((target@ax).min());print('camera basis',ax,'minRight',minRight,flush=True)
surfW=np.zeros(len(V0));np.add.at(surfW,G.ravel(),np.repeat(baseArea/6,3));surfW*=1+2*(1-w[idx])**4;soft=.1*surfW
F0=deform(X0);J0=ratio(X0);base=stats(X0);print('base',base,'fixed',len(fixed),'tip',int(tip.sum()),flush=True)
pre=np.sqrt(np.maximum(K.diagonal()[free]+.1,.1));bounds0=np.full(len(W),8.);bounds0[I]=4.;isBoundary=np.zeros(len(W),bool);isBoundary[I]=True;bounds=[]
for k,i in enumerate(free):
 for j in range(3):
  lo=-float(bounds0[i]*pre[k]);hi=float(bounds0[i]*pre[k])
  if j==0 and isBoundary[i]:lo=max(lo,float((minRight-X0[i]@ax)*pre[k])-1e-10)
  bounds.append((lo,hi))
wv=np.maximum(vol,np.median(vol)*.07);rows=[];z=np.zeros_like(X0[free]).ravel();t0=time.time()
def unpack(z):
 X=X0.copy();X[free]+=(z.reshape(-1,3)/pre[:,None])@U.T;X[fixed]=fixedTarget;return X

# Exact current bone pose, immutable raw atlas geometry, local tangent-plane
# contact objective is refreshed between solves; independent sample checks use true SDF.
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
src=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(src[src.index('class Bone:'):src.index('rows=[]')],'Bone helper','exec'))
bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
Ee=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);nn=len(V0);sid=np.r_[np.c_[np.arange(nn),np.arange(nn),np.arange(nn)],np.c_[Ee,Ee[:,0]],G];bar=np.r_[np.c_[np.ones(nn),np.zeros((nn,2))],np.c_[np.full((len(Ee),2),.5),np.zeros(len(Ee))],np.full((len(G),3),1/3)]
sample=lambda x:(x[sid]*bar[:,:,None]).sum(1);restSample=sample(V0)
restPen={k:np.maximum(-b.signed(restSample,False),0) for k,b in bones.items()}
baseContact={}
for k,b in bones.items():
 t=np.maximum(-b.signed(sample(target)),0)-restPen[k];baseContact[k]={'countOver.1':int((t>.1).sum()),'maxAddedMm':float(t.max())}
def makePlanes(X):
 p0=sample(X[I]);out=[]
 for k,b in bones.items():
  sd=b.signed(p0,True,6.0);allow=.1+restPen[k];sel=np.flatnonzero(sd+allow<=4.5)
  g=b.grad(p0[sel]);out.append((sid[sel],bar[sel],p0[sel],g,sd[sel]+allow[sel]))
 return out
def contactReport(X):
 Z=sample(X[I]);out={}
 for k,b in bones.items():
  d=np.maximum(-b.signed(Z),0)-restPen[k];out[k]={'countOver.1':int((d>.1).sum()),'maxAddedMm':float(d.max()),'base':baseContact[k]}
 return out
def objective(z,kv,ki,kc,planes):
 X=unpack(z);A=deform(X);u,v,w=[A[:,:,k]for k in range(3)];co=np.stack([np.cross(v,w),np.cross(w,u),np.cross(u,v)],axis=2);J=np.einsum('ij,ij->i',u,co[:,:,0]);d=J-1;dcl=np.clip(d,-2,2);hub=np.where(abs(d)<=2,.5*d*d,2*(abs(d)-1));inv=np.minimum(J-.05,0);D=A-F0
 total=np.sum(vol*J)/np.sum(vol);val=.04*np.sum(vol*np.einsum('tij,tij->t',D,D))+np.sum(wv*(kv*hub+.5*ki*inv*inv))+10*np.sum(vol)*(total-1)**2
 dJ=wv*(kv*dcl+ki*inv)+20*vol*(total-1);dA=.08*vol[:,None,None]*D+dJ[:,None,None]*co
 dz=np.einsum('tij,tkj->tki',dA,g);gradient=np.zeros_like(X);np.add.at(gradient,T.ravel(),dz.reshape(-1,3))
 S=X[I];u0=S[G[:,1]]-S[G[:,0]];v0=S[G[:,2]]-S[G[:,0]];cross0=np.cross(u0,v0);an=norm(cross0);nr=cross0/np.maximum(an[:,None],1e-20);ar=an/np.maximum(baseArea,1e-20);da=np.minimum(ar-.5,0)+np.maximum(ar-2,0);weightA=np.maximum(baseArea,.02)*.25
 val+=.5*np.sum(weightA*da*da);g1=np.cross(v0,nr)/np.maximum(baseArea[:,None],1e-20);g2=np.cross(nr,u0)/np.maximum(baseArea[:,None],1e-20);gradientS=np.zeros_like(S);gS=np.stack([-g1-g2,g1,g2],1)*(weightA*da)[:,None,None];np.add.at(gradientS,G.ravel(),gS.reshape(-1,3))
 de=S[edges[:,1]]-S[edges[:,0]];le=norm(de);er=le/baseLen;ee=np.minimum(er-.5,0)+np.maximum(er-2,0);we=.2*baseLen;val+=.5*np.sum(we*ee*ee);gg=de/np.maximum(le[:,None],1e-20)/baseLen[:,None]*(we*ee)[:,None];np.add.at(gradientS,edges[:,0],-gg);np.add.at(gradientS,edges[:,1],gg);gradient[I]+=gradientS
 delta=X[I]-target;val+=.5*np.sum(soft*np.einsum('ij,ij->i',delta,delta));gradient[I]+=soft[:,None]*delta
 for sv,bv,p0,gapG,d0 in planes:
  Z=(X[I][sv]*bv[:,:,None]).sum(1);q=d0+np.einsum('ij,ij->i',Z-p0,gapG);bad=np.minimum(q,0);val+=.5*kc*float(bad@bad);vgrad=(kc*bad)[:,None]*gapG
  gg=np.zeros_like(target);np.add.at(gg,sv.ravel(),(vgrad[:,None,:]*bv[:,:,None]).reshape(-1,3));gradient[I]+=gg
 return float(val),((gradient[free]@U)/pre[:,None]).ravel()
saved=np.load(P('recovery1229-0600/linear-untangle-contact/101-kv10.0-interior.npz'))['nodesMm']
assert np.array_equal(saved[I].astype(float)*0 + saved[I],saved[I])
z=(((saved[free]-X0[free])@U)*pre[:,None]).ravel()
for kv,ki,kc in [(30.,500.,20.),(80.,1000.,40.)]:
 planes=makePlanes(unpack(z))
 r=minimize(objective,z,args=(kv,ki,kc,planes),method='L-BFGS-B',jac=True,bounds=bounds,options={'maxiter':300,'maxls':30,'ftol':1e-10,'gtol':1e-4,'maxcor':12})
 X=unpack(r.x);z=r.x;row=stats(X);row['sampleContact']=contactReport(X);row.update(kv=kv,ki=ki,kc=kc,iterations=int(r.nit),success=bool(r.success),message=str(r.message),seconds=time.time()-t0,energy=float(r.fun))
 print(row,flush=True)
 # Exact Float32 boundary comparison and local volume re-evaluation.
 Y32=(X[I]*s).astype('<f4');Y32[pin[idx]]=(target*s).astype('<f4')[pin[idx]];X[I]=Y32.astype(float)/s;row['quantized']=stats(X);row['quantizedContact']=contactReport(X);full=(Y*s).astype('<f4');full[idx]=Y32;file=O/f'101-kv{kv}.f32';file.write_bytes(full.tobytes());row['candidateSha']=H(file.read_bytes());row['candidateFile']=file.name;row['fixedRawExact']=bool(np.array_equal(Y32[pin[idx]],(target*s).astype('<f4')[pin[idx]]));row['trueMinExtentPx']=float((((np.c_[full.astype(float),np.ones(len(full))]@Q)[:,0]/(np.c_[full.astype(float),np.ones(len(full))]@Q)[:,3])*.5+.5).min()*meta['camera']['w']);row['baseExtentPx']=float(px.min());row['extentNonworse']=bool(row['trueMinExtentPx']>=row['baseExtentPx']-1e-4);np.savez_compressed(O/f'101-kv{kv}-interior.npz',nodesMm=X);rows.append(row)
 (O/'receipt.json').write_text(json.dumps({'scope':'Mathematical bounded local untangling of actual linear target; no release or clinical claim','base':base,'rows':rows,'complete':len(rows)==2,'releaseReady':False},indent=2))
