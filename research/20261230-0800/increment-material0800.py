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

# A bounded-shape continuation from the already verified candidate rather than
# an unconstrained restart. Use the old candidate's local ARAP metric with
# source-absolute edge/area bands and exact volume target applied afterward.
def trial(sheet,amp,mu):
 k='v59Lat';X,F,Y,fix,labs=meshes[k];I=np.flatnonzero(labs==sheet);mp=np.full(len(X),-1,int);mp[I]=np.arange(len(I));F0=mp[F[(labs[F]==sheet).all(1)]];X0=X[I];Y0=Y[I];pin=fix[I];q=np.load(D/'v59Lat-stock-map0800.npz');ds=q['stockMotion'][I].astype(float);w=q['stockWeight'][I].astype(float);dist=q['distance'][I];zero=q['stockZero'][I]
 a=np.clip(1-w/.08,0,1);a=a*a*(3-2*a);a*=np.clip((.8-dist)/.4,0,1);movement=Y0-X0;target=Y0+amp*a[:,None]*(X0+ds-Y0)
 # Hard pin coordinates remain verified exact. Deformation target uses stock
 # motion only in the reliable low-weight zone.
 n=len(I);E=np.unique(np.sort(F0[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);ia,ib=E.T;v=Y0[ia]-Y0[ib];le=N(X0[ia]-X0[ib]);Ae=N(np.cross(X0[F0[:,1]]-X0[F0[:,0]],X0[F0[:,2]]-X0[F0[:,0]]));ew=1/np.maximum(N(v),.05)**2;deg=np.bincount(np.r_[ia,ib],weights=np.r_[ew,ew],minlength=n);area=Ae/6;va=np.bincount(F0.ravel(),weights=np.repeat(area,3),minlength=n);va=np.maximum(va,.001);data=mu*np.clip(va/np.median(va),.1,5.)*(.5+2*a)
 L=coo_matrix((np.r_[-ew,-ew,deg],(np.r_[ia,ib,np.arange(n)],np.r_[ib,ia,np.arange(n)])),shape=(n,n)).tocsr();A=L+diags(data);free=np.flatnonzero(~pin);fi=np.flatnonzero(pin);lu=splu(A[free][:,free].tocsc());rhsfix=A[free][:,fi]@Y0[fi]
 def solve(rhs):
  z=Y0.copy();z[free]=lu.solve(rhs[free]-rhsfix);return z
 p=solve(L@Y0+data[:,None]*target)
 for step in range(12):
  d=p[ia]-p[ib];cov=np.zeros((n,3,3));vv=np.einsum('ni,nj->nij',d,v)*ew[:,None,None]
  for i in range(3):
   for j in range(3):cov[:,i,j]=np.bincount(np.r_[ia,ib],weights=np.r_[vv[:,i,j],vv[:,i,j]],minlength=n)
  U,_,V=np.linalg.svd(cov);rot=U@V;bad=np.linalg.det(rot)<0;U[bad,:,-1]*=-1;rot[bad]=U[bad]@V[bad];ee=(np.einsum('nij,nj->ni',rot[ia]+rot[ib],v))*.5*ew[:,None];rhs=data[:,None]*target
  for j in range(3):rhs[:,j]+=np.bincount(np.r_[ia,ib],weights=np.r_[ee[:,j],-ee[:,j]],minlength=n)
  p=solve(rhs)
 # PBD projection onto absolute source edge and triangle area bands.
 ctr=X0.mean(0)
 def vol(z):
  t=z[F0]-ctr;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
 rv=vol(X0);vb=vol(Y0);invm=(~pin).astype(float)
 def bm(z): 
  e=N(z[ia]-z[ib])/le;aa=N(np.cross(z[F0[:,1]]-z[F0[:,0]],z[F0[:,2]]-z[F0[:,0]]))/Ae;return (int(((e<.5)|(e>2)).sum()),int(((aa<.5)|(aa>2)).sum()),vol(z)/rv)
 print('raw inc',sheet,amp,mu,bm(p),float(N(p-Y0).max()),flush=True)
 def add(g,c,ids,vals,active):
  ids=ids[active];v=vals[active]
  for j in range(3):g[:,j]+=np.bincount(ids,weights=v[:,j],minlength=n)
  c+=np.bincount(ids,weights=np.ones(len(ids)),minlength=n)
 for it in range(350):
  g=np.zeros_like(p);count=np.zeros(n)
  u=p[ia]-p[ib];ln=N(u);e=ln/np.maximum(le,1e-30);targetLen=np.clip(e,.502,1.998)*le;err=ln-targetLen;active=(np.abs(err)>1e-12)&(invm[ia]+invm[ib]>0);den=np.maximum(invm[ia]+invm[ib],1);d=(err/(np.maximum(ln,1e-30)*den))[:,None]*u
  add(g,count,ia,-d*invm[ia,None],active&(invm[ia]>0));add(g,count,ib,d*invm[ib,None],active&(invm[ib]>0))
  a0,b0,c0=p[F0].transpose(1,0,2);ab=b0-a0;ac=c0-a0;cross=np.cross(ab,ac);an=N(cross);nr=cross/np.maximum(an[:,None],1e-30);grb=np.cross(ac,nr);grc=np.cross(nr,ab);gra=-grb-grc;ar=an/Ae;err=an-np.clip(ar,.502,1.998)*Ae;den=np.sum(np.stack([N(gra)**2,N(grb)**2,N(grc)**2],1)*invm[F0],1);sel=(np.abs(err)>1e-12)&(den>1e-30);f=err/np.maximum(den,1e-30)
  for j,gr in enumerate([gra,grb,grc]):add(g,count,F0[:,j],-f[:,None]*gr*invm[F0[:,j],None],sel&(invm[F0[:,j]]>0))
  p+=.8*g/np.maximum(count[:,None],1);p[pin]=Y0[pin]
  # If component volume outside the acceptance band, adjust gently along exact
  # signed volume gradient. Do not quietly change minimum volume or hard pins.
  if it%5==0:
   vc=vol(p);vv=vc/rv;vt=np.clip(vv,.9501,1.0499)*rv
   if abs(vt-vc)>1e-8:
    t=p[F0]-ctr;vg=np.zeros_like(p)
    for j in range(3):np.add.at(vg,F0[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
    vg[pin]=0;dp=(vt-vc)*vg/max(float(np.sum(vg*vg)),1e-30);p+=np.clip(dp,-.04,.04)*.7;p[pin]=Y0[pin]
  if it%50==0:print('project',it,bm(p),flush=True)
  if it%10==0:
   z=(p*S).astype('<f4').astype(float)/S;be,bf,vv=bm(z)
   if be==bf==0 and .95<=vv<=1.05:p=z;break
 z=(p*S).astype('<f4').astype(float)/S;V=Y.copy();V[I]=z;me=metrics(X,F,V,labs);row=save(f'increment-sheet{sheet}-{amp:g}-{mu:g}',{'v59Lat':V},me);row['sheet']=sheet;row['amp']=amp;row['mu']=mu;row['projectionIterations']=it+1;return row
sheet=int(sys.argv[1])if len(sys.argv)>1 else 7;mu=float(sys.argv[2])if len(sys.argv)>2 else .015
out=[]
for amp in [.05,.15,.35,.65]:
 row=trial(sheet,amp,mu);print(json.dumps(row),flush=True);out.append(row);(D/f'increment-sheet{sheet}-{mu:g}0800.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
