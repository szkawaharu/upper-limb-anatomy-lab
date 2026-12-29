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

p=D/'repaired-repaired-increment-sheet7-0.05-0.0150800.npz';q=np.load(p);V=orig.copy();V[q['index']]=q['position'];V=V.astype(float)/S;X,F,Y,fix,labs=meshes['v59Lat'];d=V[:nlat]-Y
risk=set()
old=json.load(open(Q/'combined-serr-self-contact0730.json'))['rows'][0];new=json.load(open(D/'increment-contact0800.json'))['rows'][0];A={tuple(x)for x in old['newPairs']};B={tuple(x)for x in new['newPairs']};add=B-A
risk.update(F[np.array([x[0]for x in sorted(add)],int)].ravel().tolist())
# Incorporate any additional bone/stock neighbor witnesses already available.
qbone=D/(p.stem+'-bone0730.json')
if qbone.exists():
 b=json.load(open(qbone))
 for row in b['rows']:
  for key in ['restRelative','priorPoseRelative']:
   ids=[i for i in row[key].get('violationIDs',[])+row[key].get('unresolvedIDs',[]) if i<len(F)]
   if ids:risk.update(F[ids].ravel().tolist())
qnb=D/(p.stem+'-stock-neighbors0730.json')
if qnb.exists():
 rr=json.load(open(qnb))
 for row in rr['rows']:
  ids=[int(i)for i,j in row.get('addedPairs',[])if i<len(F)]
  if ids:risk.update(F[ids].ravel().tolist())
# Additional source sheet local nonadjacent/shared risks and internal interfaces.
qself=D/(p.stem+'-self-sheet0730.json')
if qself.exists():
 rr=json.load(open(qself))
 for row in rr['rows']:
  if row.get('part')=='7':
   ff=F[(labs[F]==7).all(1)]
   for key in ['nonadjacent','shared']:
    pp0=row[key].get('addedPairs',[])
    if pp0:risk.update(ff[np.array(pp0).ravel()].ravel().tolist())
  if row.get('pair') and '7' in row['pair']:
   aa0=row['pair'].index('7');ff=F[(labs[F]==7).all(1)];pp0=row.get('addedPairs',[])
   if pp0:risk.update(ff[np.array(pp0)[:,aa0]].ravel().tolist())
focus=[]
for c in cams:
 view=c['view'];cam=c['camera'];w,h=cam['w'],cam['h'];depth=cache[view+'-bgdepth'].copy();lab=cache[view+'-bgid'].copy();face=np.full((h,w),-1,np.int32);bu=np.zeros((h,w),np.float32);bv=bu.copy();tar,x,y,z,sc=cam_params(cam)
 for k,(A0,F0,Y0,fix0,lab0) in meshes.items():
  v=(V[:nlat]if k=='v59Lat'else V[nlat:])*S-tar;t=np.ascontiguousarray(np.c_[w/2+v@x*sc,h/2-v@y*sc,v@z]);fn(t,np.ascontiguousarray(F0,dtype=np.uint32),len(F0),w,h,names.index(k),depth,lab,face,bu,bv)
 target=cache[view+'-confirmed'];ok=target&(lab==names.index('v59Lat'));focus.extend(F[face[ok]].ravel().tolist())
 print('focus',view,int(ok.sum()),len(np.unique(face[ok])),flush=True)
focus=np.unique(focus);risk=np.array(sorted(risk),int);assert len(focus)>0
from scipy.sparse.csgraph import dijkstra
a,b=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0).T;le=N(X[a]-X[b]);graph=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(X),len(X))).tocsr()
df=dijkstra(graph,indices=focus,min_only=True,directed=False);dr=dijkstra(graph,indices=risk,min_only=True,directed=False);print('focus nodes',len(focus),'risk',len(risk),'focus/risk distance',np.quantile(dr[focus],[0,.1,.5,.9,1]),flush=True)
# Keep exact guarded pose on conflict faces and nearby. Taper on source mesh
# topology, rather than moving attachment points or hiding bones.
out=[]
np.savez_compressed(D/'focus-risks0800.npz',focus=focus,risk=risk,df=df,dr=dr)
for rr in [8.,10.,18.]:
 for guard in [2.,4.]:
  u=np.clip(1-df/rr,0,1);u=u*u*(3-2*u);g=np.clip(dr/guard,0,1);g=g*g*(3-2*g);wt=u*g;wt[fix]=0
  Z=Y+d*wt[:,None];Z=(Z*S).astype('<f4').astype(float)/S;me=metrics(X,F,Z,labs);row=save(f'guard-focus2-{rr:g}-{guard:g}',{'v59Lat':Z},me);row['focusRadius']=rr;row['riskRadius']=guard;row['focusNodes']=len(focus);row['riskNodes']=len(risk);row['newPairRisks']=len(add);row['active']=int((wt>0).sum());out.append(row);print(json.dumps(row),flush=True);(D/'guard-focus2-0800.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
