"""Research static 87-degree alternative broad material field using
verified original stock source motion as a soft target, including exact
pre-existing zero-motion region. No additional hard anatomical supports: existing source owners exact;
coincident source seams constrained to co-move exactly, not fixed to prior
unqualified pose. Separate research alternative, prior proof not inherited.
ARAP local-rotation energy, not acceptance. Shape and actual-source CPU
visual metrics are separate; exact bone/self/contact tests required."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,ctypes as C
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
R=Path('research');D=Path('../../work0800/results');O=Path('../results');Q=Path('../../work0730/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def nr(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
lf=nr('faces').reshape(-1,3).astype(int);lat=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');serr=q['positionsF32'];G=q['faces'].astype(int);orig=np.r_[lat,serr];nlat=len(lat);p=Q/'combined-serr-self0730.npz';assert H(p.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';patch=np.load(p);raw=orig.copy();raw[patch['index']]=patch['position'];cur=raw.astype(float)/S
idx=nr('sourceIndex');pins=idx[nr('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());cLat=np.zeros(len(lat),bool);cLat[pins]=True;cS=q['classes']!=0
meshes={'v59Lat':(nr('sourceFloat32').astype(float)/S,lf,cur[:nlat],cLat,labels),'v58Serratus':(q['restF32'].astype(float)/S,G,cur[nlat:],cS,np.zeros(len(serr),int))}
# CPU coverage metrics are an actual-pixel corroborating diagnostic (not real rendering).
lib=C.CDLL(str((D/'raster0800.so').resolve()));fn=lib.raster;fn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS'),C.c_int64,C.c_int,C.c_int,C.c_int,np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS')]
cache=np.load(D/'raster-cache0800.npz');names=list(cache['names']);bones=np.arange(17,len(names));cams=json.load(open(D/'visual-layer0800.json'))['rows']
def cam_params(cam):
 yaw=cam['yaw'];pitch=cam['pitch'];tar=np.array(cam['target']);z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=N(x);y=np.cross(z,x);return tar,x,y,z,cam['h']/cam['zoom']
def visual(data):
 results=[]
 for c in cams:
  view=c['view'];cam=c['camera'];w,h=cam['w'],cam['h'];depth=cache[view+'-bgdepth'].copy();lab=cache[view+'-bgid'].copy();face=np.full((h,w),-1,np.int32);bu=np.zeros((h,w),np.float32);bv=bu.copy();tar,x,y,z,sc=cam_params(cam)
  for k,(X,F,Y,fix,lab0) in meshes.items():
   v=data.get(k,Y)*S-tar;t=np.ascontiguousarray(np.c_[w/2+v@x*sc,h/2-v@y*sc,v@z]);fn(t,np.ascontiguousarray(F,dtype=np.uint32),len(F),w,h,names.index(k),depth,lab,face,bu,bv)
  old=np.isin(cache[view+'-guarded-id'],bones);now=np.isin(lab,bones);target=cache[view+'-confirmed'];results.append({'view':view,'confirmedRecovered':int((target&~now&(lab>=0)).sum()),'confirmedTotal':int(target.sum()),'recoveredFromCurrentCPU':int((old&~now&(lab>=0)).sum()),'newBoneVsGuardedCPU':int((now&~old).sum()),'newBoneWhereStockActualRed':int((now&~old&cache[view+'-actualStockRed']).sum()),'boneCount':int(now.sum())})
 return results
def metrics(X,F,Z,labs):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);ar=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));e=N(Z[E[:,1]]-Z[E[:,0]])/le;a=N(np.cross(Z[F[:,1]]-Z[F[:,0]],Z[F[:,2]]-Z[F[:,0]]))/ar
 def vol(v,f,ctr):
  t=v[f]-ctr;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
 vo={};parts=[]
 for k in np.unique(labs):
  f=F[(labs[F]==k).all(1)]
  if len(f)<20:continue
  ctr=X[np.unique(f)].mean(0);rv=vol(X,f,ctr);vo[str(k)]=vol(Z,f,ctr)/rv
  em=(labs[E[:,0]]==k)&(labs[E[:,1]]==k);am=(labs[F]==k).all(1);parts.append({'id':int(k),'edgeBad':int((((e<.5)|(e>2))&em).sum()),'faceBad':int((((a<.5)|(a>2))&am).sum())})
 return {'edgeBad':int(((e<.5)|(e>2)).sum()),'faceBad':int(((a<.5)|(a>2)).sum()),'volumes':vo,'parts':parts}
def prepare(k,mode,mu):
 X,F,Y,fix,labs=meshes[k];q=np.load(D/f'{k}-stock-map0800.npz');ds=q['stockMotion'].astype(float);wstock=q['stockWeight'].astype(float);dist=q['distance'];zero=q['stockZero'];native=Y-X
 # Soft target in reliable original low-motion source band, with continuous
 # fade to original native field. Full transfer is separately compared.
 if mode=='zero':
  w=np.clip(1-wstock/.15,0,1);w=w*w*(3-2*w);w*=np.clip((1.-dist)/.5,0,1);tar=X+native*(1-w[:,None])+ds*w[:,None]
 elif mode=='full':tar=X+ds
 else:raise ValueError(mode)
 n=len(X);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);a,b=E.T;v=X[a]-X[b];le=N(v);ew=1/np.maximum(le,.06)**2;deg=np.bincount(np.r_[a,b],weights=np.r_[ew,ew],minlength=n)
 # area-weighted target; mesh-independent relative control. Preserve thin edges
 # by limiting inverse edge weight only at numerical micromesh scales.
 area=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/6
 va=np.bincount(F.ravel(),weights=np.repeat(area,3),minlength=n);va=np.maximum(va,.001)
 # Per-node data strength comparable to local graph; don't let degenerately fine
 # triangles dominate global material target. Larger strength in exact stock-zero zone.
 data=mu*np.clip(va/np.median(va),.1,5.)*(1.+1.5*zero)
 L=coo_matrix((np.r_[-ew,-ew,deg],(np.r_[a,b,np.arange(n)],np.r_[b,a,np.arange(n)])),shape=(n,n)).tocsr()
 A=L+diags(data);free=np.flatnonzero(~fix);fi=np.flatnonzero(fix);A0=A[free][:,free].tocsc();start=time.monotonic();lu=splu(A0);rhsfix=A[free][:,fi]@Y[fi]
 print('matrix',k,mode,mu,len(free),'factorSec',time.monotonic()-start,flush=True)
 def solve(rhs):
  z=Y.copy();z[free]=lu.solve((rhs[free]-rhsfix));return z
 # Laplacian displacement seed, same hard supports.
 p=solve(L@X+data[:,None]*tar);yield p,'lap'
 # Standard ARAP local/global updates; weighted 3x3 covariance per vertex.
 for step in range(1,19):
  d=p[a]-p[b];cov=np.zeros((n,3,3))
  vv=np.einsum('ni,nj->nij',d,v)*ew[:,None,None]
  for i in range(3):
   for j in range(3):cov[:,i,j]=np.bincount(np.r_[a,b],weights=np.r_[vv[:,i,j],vv[:,i,j]],minlength=n)
  U,_,V=np.linalg.svd(cov);rot=U@V;bad=np.linalg.det(rot)<0;U[bad,:,-1]*=-1;rot[bad]=U[bad]@V[bad];e=(np.einsum('nij,nj->ni',rot[a]+rot[b],v))*.5*ew[:,None]
  rhs=data[:,None]*tar
  for j in range(3):rhs[:,j]+=np.bincount(np.r_[a,b],weights=np.r_[e[:,j],-e[:,j]],minlength=n)
  z=solve(rhs);p=z
  if step in [3,8,18]:yield p,str(step)
# Save selected fields as raw cumulative patches, same original source indexing.
def save(name,data,details):
 V=np.r_[data.get('v59Lat',meshes['v59Lat'][2]),data.get('v58Serratus',meshes['v58Serratus'][2])];z=(V*S).astype('<f4');assert np.array_equal(z[:nlat][cLat],raw[:nlat][cLat])and np.array_equal(z[nlat:][cS],raw[nlat:][cS]);I=np.flatnonzero((z!=orig).any(1));p=D/f'{name}0800.npz';np.savez_compressed(p,index=I.astype('<u4'),position=z[I],latCount=nlat);return {'file':p.name,'sha':H(p.read_bytes()),'details':details,'maxMoveVsGuardedMm':float(N(V-cur).max()),'visual':visual(data)}

# Rebuild the source-native field from original stock weights and exact existing
# anchor transforms. No new hard pin; all existing owner and seam bytes fixed.
# Dual-quaternion interpolation retains rigid local motion better than displacement
# averaging, but still must pass exact source edge/area, volume, and contact.
from scipy.spatial.transform import Rotation
rig=json.load(open(O/'rig-stock86-87.json'))['87']
def qmul(a,b):
 av=a[...,:3];aw=a[...,3:4];bv=b[...,:3];bw=b[...,3:4];return np.concatenate([aw*bv+bw*av+np.cross(av,bv),aw*bw-np.sum(av*bv,axis=-1,keepdims=True)],axis=-1)
def conj(a):return np.r_[-1,-1,-1,1]*a
def dq_for(n):
 if n=='trunk':return np.array([0.,0,0,1]),np.zeros(4)
 b=rig[n];q=np.asarray(b['q'],float);t=(np.asarray(b['p'])-Rotation.from_quat(q).apply(b['rest']))/S;d=.5*qmul(np.r_[t,0.],q)
 if q[3]<0:q=-q;d=-d
 return q,d
def dq_apply(X,W,keys):
 a=np.array([dq_for(n)[0]for n in keys]);b=np.array([dq_for(n)[1]for n in keys]);q=W@a;d=W@b;ln=N(q);q=q/ln[:,None];d=d/ln[:,None];d-=q*np.sum(q*d,axis=1)[:,None];t=2*qmul(d,conj(q))[:,:3];return Rotation.from_quat(q).apply(X)+t
def weightfield(k,lam):
 X,F,Y,fix,labs=meshes[k];q=np.load(D/f'{k}-stock-map0800.npz');ws=np.clip(q['stockWeight'].astype(float),0,1);dist=q['distance'];zero=q['stockZero'];n=len(X)
 if k=='v59Lat':
  # Three anchors as dictated by existing source owner classes.
  keys=['trunk','scapula','humerus'];target=np.c_[1-ws,np.zeros(n),ws];owner=np.full(n,-1,int)
  localidx=nr('sourceIndex');pidx=localidx[nr('pins')];oc=nr('owners');assert len(oc)==len(pidx);owner[pidx]=oc.astype(int)
 else:
  keys=['trunk','scapula'];target=np.c_[1-ws,ws];owner=np.full(n,-1,int);owner[qSclass==1]=0;owner[qSclass==2]=1
 # Pin weights only for known owner semantics; exact pinned positions still enforced separately.
 fi=np.flatnonzero(owner>=0);free=np.flatnonzero(owner<0);target[fi]=np.eye(len(keys))[owner[fi]]
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);a,b=E.T;le=N(X[a]-X[b]);ew=1/np.maximum(le,.10)**2;deg=np.bincount(np.r_[a,b],weights=np.r_[ew,ew],minlength=n);data=np.maximum(.02,np.clip(1-dist/1.5,.05,1))*(1+4*zero)
 L=coo_matrix((np.r_[-ew,-ew,deg],(np.r_[a,b,np.arange(n)],np.r_[b,a,np.arange(n)])),shape=(n,n)).tocsr();A=lam*L+diags(data);lu=splu(A[free][:,free].tocsc());W=target.copy();W[free]=lu.solve(data[free,None]*target[free]-A[free][:,fi]@W[fi]);W=np.clip(W,0,1);W/=W.sum(1)[:,None]
 ties=[]
 if k=='v59Lat':
  # Every exact same source coordinate moves as one point; no new anchor.
  # The old research seam freeze is not an anatomical owner assignment.
  _,groups,ct=np.unique(X,axis=0,return_inverse=True,return_counts=True)
  for g in np.flatnonzero(ct>1):
   ix=np.flatnonzero(groups==g);own=owner[ix];known=np.unique(own[own>=0]);assert len(known)<=1
   wt=np.eye(len(keys))[known[0]]if len(known)else W[ix].mean(0);W[ix]=wt;ties.append(ix)
 Z=dq_apply(X,W,keys);moved=Z-Y
 # Enforce all existing fixed positions including the exact source-coincident seams.
 # Spread small correction via harmonic boundary field to avoid abrupt patch; known
 # original owners are independently checked prior to override.
 e0=float(N(moved[fi]).max(initial=0));pre=Z.copy();fixed0=np.flatnonzero(fix);free0=np.flatnonzero(~fix);C0=np.zeros_like(Z);C0[fixed0]=Y[fixed0]-Z[fixed0];Q=4*L+diags(np.full(n,.1));lu0=splu(Q[free0][:,free0].tocsc());C0[free0]=lu0.solve(-Q[free0][:,fixed0]@C0[fixed0]);Z+=C0;Z[fix]=Y[fix]
 if k=='v59Lat':
  for ix in ties:
   pinix=ix[fix[ix]]
   z=Y[pinix[0]]if len(pinix)else Z[ix].mean(0)
   if len(pinix):assert np.array_equal(Y[pinix],np.broadcast_to(z,Y[pinix].shape))
   Z[ix]=z
  assert all(np.array_equal((Z[ix]*S).astype('<f4'),np.broadcast_to((Z[ix[0]]*S).astype('<f4'),(len(ix),3)))for ix in ties)
 return Z,{'weightsMin':float(W.min()),'weightMax':float(W.max()),'nativeOwnerPreOverrideErrorMm':e0,'fixedCorrectionMaxMm':float(N(C0).max()),'knownOwners':len(fi),'sourceCoincidentGroups':len(ties),'sourceCoincidentPreserved':True,'zeroMedianMotionMm':float(np.median(N(Z[zero]-X[zero])))}
qSclass=q['classes']
res=[]
for lam in [.05,.5,5.,50.]:
 out={}
 for k,(X,F,Y,fix,labs) in meshes.items():
  V,meta=weightfield(k,lam);V=(V*S).astype('<f4').astype(float)/S;me=metrics(X,F,V,labs);me.update(meta);row=save(f'dqs-tied-{lam:g}-{k}',{k:V},me);print(json.dumps(row),flush=True);res.append(row);out[k]=V
 me={k:metrics(meshes[k][0],meshes[k][1],v,meshes[k][4])for k,v in out.items()};row=save(f'dqs-tied-{lam:g}-combined',out,me);print(json.dumps(row),flush=True);res.append(row);(D/'dqs-tied-source-rebuild0800.json').write_text(json.dumps({'scope':__doc__,'rows':res,'releaseReady':False},indent=2))
