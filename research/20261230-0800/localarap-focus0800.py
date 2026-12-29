"""Research static 87-degree alternative broad material field using
verified original stock source motion as a soft target, including exact
pre-existing zero-motion region. No additional hard anatomical supports:
all already-fixed source owners/coincident seams retain exact bytes.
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
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());cLat=np.zeros(len(lat),bool);cLat[list(fixed)]=True;cS=q['classes']!=0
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

# Solve smooth LOCAL current-metric ARAP displacement, rather than directly
# multiplying a large field by a mask. Exact hard baseline on all risk faces,
# original owner pins and outside local support; risk nodes are computational
# guards, not anatomical assignments. Only source-confirmed visual focus drives.
p=D/'repaired-repaired-increment-sheet7-0.05-0.0150800.npz';q=np.load(p);v=orig.copy();v[q['index']]=q['position'];V=v.astype(float)/S;X,F,Y,fix,labs=meshes['v59Lat'];delta=V[:nlat]-Y;R0=np.load(D/'focus-risks0800.npz');df=R0['df'];dr=R0['dr'];risk=R0['risk'];I=np.flatnonzero(labs==7);mp=np.full(len(X),-1,int);mp[I]=np.arange(len(I));f=mp[F[(labs[F]==7).all(1)]];x=X[I];y=Y[I];n=len(I);E=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);a,b=E.T;v=y[a]-y[b];le=N(v);ew=1/np.maximum(le,.08)**2;deg=np.bincount(np.r_[a,b],weights=np.r_[ew,ew],minlength=n);L=coo_matrix((np.r_[-ew,-ew,deg],(np.r_[a,b,np.arange(n)],np.r_[b,a,np.arange(n)])),shape=(n,n)).tocsr()
area=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]))/6;va=np.bincount(f.ravel(),weights=np.repeat(area,3),minlength=n);va=np.maximum(va,.001)
out=[]
for support in [15.,30.]:
 for mu in [.03,.15]:
  for amp in [.5,1.]:
   hard=fix[I]|(df[I]>=support)|np.isin(I,risk);free=np.flatnonzero(~hard);fixed0=np.flatnonzero(hard)
   u=np.clip(1-df[I]/8,0,1);u=u*u*(3-2*u);g=np.clip(dr[I]/3,0,1);g=g*g*(3-2*g)
   tar=y+amp*delta[I]*(u*g)[:,None];data=mu*np.clip(va/np.median(va),.1,5.)*(.15+5*u*g)
   A=L+diags(data);lu=splu(A[free][:,free].tocsc());rhsfix=A[free][:,fixed0]@y[fixed0]
   def solve(rhs):z=y.copy();z[free]=lu.solve(rhs[free]-rhsfix);return z
   z=solve(L@y+data[:,None]*tar)
   for step in range(10):
    dv=z[a]-z[b];cov=np.zeros((n,3,3));vv=np.einsum('ni,nj->nij',dv,v)*ew[:,None,None]
    for i in range(3):
     for j in range(3):cov[:,i,j]=np.bincount(np.r_[a,b],weights=np.r_[vv[:,i,j],vv[:,i,j]],minlength=n)
    U,_,V0=np.linalg.svd(cov);rot=U@V0;bad=np.linalg.det(rot)<0;U[bad,:,-1]*=-1;rot[bad]=U[bad]@V0[bad];ee=(np.einsum('nij,nj->ni',rot[a]+rot[b],v))*.5*ew[:,None];rhs=data[:,None]*tar
    for j in range(3):rhs[:,j]+=np.bincount(np.r_[a,b],weights=np.r_[ee[:,j],-ee[:,j]],minlength=n)
    z=solve(rhs)
   V=Y.copy();V[I]=z;V=(V*S).astype('<f4').astype(float)/S;me=metrics(X,F,V,labs);row=save(f'localarap-{support:g}-{mu:g}-{amp:g}',{'v59Lat':V},me);row.update({'active':len(free),'support':support,'mu':mu,'amp':amp});out.append(row);print(json.dumps(row),flush=True);(D/'localarap-focus0800.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
