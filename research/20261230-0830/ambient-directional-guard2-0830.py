"""Static 87-degree shared piecewise-affine ambient deformation field using
verified original reference source target, clipped by necessary geodesic pin bounds
and inter-body clearance envelope. Fixed supports unchanged. No additional hard anatomical supports:
all already-fixed source owners/coincident seams retain exact bytes.
ARAP local-rotation energy, not acceptance. Shape and actual-source CPU
visual metrics are separate; exact bone/self/contact tests required."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,ctypes as C
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');OUT=Path('../../work0830/results');O=Path('../results');Q=Path('../../work0730/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def nr(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
lf=nr('faces').reshape(-1,3).astype(int);lat=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');serr=q['positionsF32'];G=q['faces'].astype(int);orig=np.r_[lat,serr];nlat=len(lat);p=Q/'combined-serr-self0730.npz';assert H(p.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';patch=np.load(p);raw=orig.copy();raw[patch['index']]=patch['position'];patch=np.load(D/'localarap-risk-revert-40800.npz');raw[patch['index']]=patch['position'];cur=raw.astype(float)/S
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
# Screened displacement field on current exact mesh, bounded by
# the geometric clearance guard, source geodesic target and original owners.
# Guard cap is not a proof of contact safety; independent exact audits follow.
"""Same ambient map on both native muscles, fixed original bone/stock neighbor
geometry cells and existing anatomical owner/seam constraints. This is an
exploratory contact-reducing method, not exact continuous face proof."""
import re,os
from scipy.spatial.transform import Rotation
from scipy.sparse.linalg import spsolve
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'] and len(rr['source'])==17;pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Ffull=np.r_[lf,G+nlat].astype(np.uint32);rest=np.r_[meshes['v59Lat'][0],meshes['v58Serratus'][0]];labs0=np.r_[labels,np.full(len(serr),10)];fixed=np.r_[cLat,cS]
# Source target envelope with exact existing pin distances. Use a soft target
# for original zero-motion high-displacement region, and keep other material
# as a lower-weight zero-displacement cost rather than arbitrarily moving it.
delta=[];wtarget=[];rootmask=[]
for k in meshes:
 X,F,Y,fix,labs=meshes[k];q=np.load(D/f'{k}-stock-map0800.npz');env=np.load(OUT/f'{k}-pin-target-envelope0830.npz');T=env['target'].astype(float);w=np.clip(1-q['stockWeight']/.12,0,1);w=w*w*(3-2*w);w*=np.clip((.8-q['distance'])/.4,0,1)
 delta.append((T-Y)*w[:,None]);wtarget.append(w);rootmask.append(q['stockZero']&(N(Y-X)>30))
delta=np.concatenate(delta);wtarget=np.concatenate(wtarget);rootmask=np.concatenate(rootmask);sel=(N(delta)>8)&np.isin(labs0,[7,8,9,10,0])&~fixed
h=float(sys.argv[1])if len(sys.argv)>1 else 8.;amp=float(sys.argv[2])if len(sys.argv)>2 else .20;mode=sys.argv[3]if len(sys.argv)>3 else 'strict'
org=np.floor(cur[sel].min(0)/h)*h-2*h;hi=np.ceil(cur[sel].max(0)/h)*h+2*h;sh=np.round((hi-org)/h).astype(int)+1;nx,ny,nz=sh;n=int(np.prod(sh));stride=np.array([ny*nz,nz,1]);print('grid',sh,n,'targets',int(sel.sum()),flush=True)
def basis(v):
 z=(v-org)/h;lo=np.floor(z).astype(int);frac=z-lo;valid=((lo>=0)&(lo+1<sh)).all(1);ids=np.flatnonzero(valid);L=lo[ids];fr=frac[ids];order=np.argsort(-fr,axis=1);f=np.take_along_axis(fr,order,axis=1);w=np.c_[1-f[:,0],f[:,0]-f[:,1],f[:,1]-f[:,2],f[:,2]];i0=L@stride;s=stride[order];I=np.c_[i0,i0+s[:,0],i0+s[:,0]+s[:,1],i0+s.sum(1)];assert np.max(abs(w.sum(1)-1))<1e-12;return ids,I,w
ids,ind,ww=basis(cur);M=coo_matrix((ww.ravel(),(np.repeat(np.arange(len(ids)),4),ind.ravel())),shape=(len(ids),n)).tocsr();varea=N(np.cross(rest[Ffull[:,1]]-rest[Ffull[:,0]],rest[Ffull[:,2]]-rest[Ffull[:,0]]))/6;area=np.bincount(Ffull.ravel(),weights=np.repeat(varea,3),minlength=len(rest));weights=np.clip(area[ids]/(h*h),1e-6,2)*(0.12+2*wtarget[ids]);tar=delta[ids]*amp
# Mark all grid nodes whose cells could intersect any stationary geometry.
# This is conservative over triangle AABBs. It guarantees zero map inside
# those cells (assuming exact grid interpolation), not collision clearance
# of un-subdivided transformed triangles, which are independently audited.
lib=C.CDLL(str((OUT/'ambient-mark0830.so').resolve()));markfn=lib.mark;markfn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS'),C.c_long,C.c_double,C.c_double,C.c_double,C.c_double,C.c_int,C.c_int,C.c_int,np.ctypeslib.ndpointer(np.uint8,flags='C_CONTIGUOUS')];markfn.restype=C.c_int
fixedGrid=np.zeros(n,np.uint8);q=fixedGrid.reshape(tuple(sh));q[0]=q[-1]=1;q[:,0]=q[:,-1]=1;q[:,:,0]=q[:,:,-1]=1
def mark(v,f):
 old=int(fixedGrid.sum());cnt=markfn(np.ascontiguousarray(v,dtype=np.float64),np.ascontiguousarray(f,dtype=np.uint32),len(f),*org,h,*map(int,sh),fixedGrid);return cnt,int(fixedGrid.sum())-old
fixedGrid[ind[fixed[ids]].ravel()]=1
fixedGrid[ind[np.isin(labs0[ids],[1,2,3,4,5,6])].ravel()]=1
obstacles=[]
for r in rr['source']:
 k=r['id']
 if k in ('v59Lat','v58Serratus'):continue
 v=get(S0,pose['files'][k],'<f4').astype(float)/S;f=get(S0/'reference',r['files']['faces'],'<u4')
 # In soft experimental variant freeze grid only around actual fixed vertex
 # positions, not obstacle faces; strict is the conservative first option.
 if mode=='strict':o=mark(v,f)
 else:
  ix,ii,w=basis(v);old=int(fixedGrid.sum());fixedGrid[ii.ravel()]=1;o=(len(ix),int(fixedGrid.sum())-old)
 obstacles.append([k,*o])
tr=np.load(Q/'trap87-corrected0730.npz');assert H(tr['position'].astype('<f4').tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c';obstacles.append(['correctedTrap',*mark(tr['position'].astype(float)/S,tr['faces'])])
AT=Path('/tmp/atlas0530');atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bones0={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones0.update({r['id']:r['file']for r in man});assert len(bones0)==82
rig=json.load(open(O/'rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
for k,fn0 in bones0.items():
 raw0=(AT/fn0).read_bytes();r=ids0[fn0[:-4]];assert H(raw0)==r['sha256'] and hashlib.sha1(f'blob {len(raw0)}\0'.encode()+raw0).hexdigest()==r['gitBlobSha1'];num=int(np.frombuffer(raw0,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(raw0,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];r=rig.get(k,identity);v=Rotation.from_quat(r['q']).apply(v-np.asarray(r['rest'])/S)+np.asarray(r['p'])/S;f=np.arange(len(v),dtype=np.uint32).reshape(-1,3);obstacles.append([k,*mark(v,f)])
print('fixed obstacle nodes',int(fixedGrid.sum()),'free',int(n-fixedGrid.sum()),flush=True)
# Exact native shape measurement; reserve-critical cells are locked before
# optimization, not silently accepting an edge/face violation.
E=np.unique(np.sort(Ffull[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);Le=N(rest[E[:,1]]-rest[E[:,0]]);Ar=N(np.cross(rest[Ffull[:,1]]-rest[Ffull[:,0]],rest[Ffull[:,2]]-rest[Ffull[:,0]]))
def ratios(v):
 e=N(v[E[:,1]]-v[E[:,0]])/Le;a=N(np.cross(v[Ffull[:,1]]-v[Ffull[:,0]],v[Ffull[:,2]]-v[Ffull[:,0]]))/Ar;return e,a
er,ar=ratios(cur);assert ((er>=.5)&(er<=2)).all()and ((ar>=.5)&(ar<=2)).all()
def mark_v(vertices):
 ii,j,w=basis(cur[np.unique(vertices)]);fixedGrid[j.ravel()]=1
mark_v(np.r_[E[(er<.503)|(er>1.997)].ravel(),Ffull[(ar<.503)|(ar>1.997)].ravel()])
# Exact triangle identity risks of the previous unsplit ambient candidate.
# Freeze complete grid cells traversed by implicated source triangles,
# so these material faces return to baseline without local chord changes.
partF={str(k):Ffull[(labs0[Ffull]==k).all(1)] for k in [0,7,8,9,10]}
riskF=[]
baseTag='ambient-6-0.2-strict0830'
r=json.load(open(OUT/'ambient-6-contact-proof0830.json'))['rows'][0]
for i,j in r['addedPairs']:riskF.extend([lf[i],G[j]+nlat])
for r in json.load(open(OUT/(baseTag+'-self-sheet0730.json')))['rows']:
 if 'part'in r:
  for k0 in ['nonadjacent','shared']:
   for i,j in r[k0]['addedPairs']:riskF.extend([partF[r['part']][i],partF[r['part']][j]])
 else:
  k,l=r['pair']
  for i,j in r['addedPairs']:riskF.extend([partF[k][i],partF[l][j]])
for r in json.load(open(OUT/(baseTag+'-bone0730.json')))['rows']:
 for k0 in ['restRelative','priorPoseRelative']:
  for i in r[k0].get('violationIDs',[])+r[k0].get('unresolvedIDs',[]):riskF.append(Ffull[i])
for r in json.load(open(OUT/(baseTag+'-stock-neighbors0730.json')))['rows']:
 for i,j in r['addedPairs']:riskF.append(Ffull[i])
# Additional exact shared/nonadjacent risk identity from the direction-aware
# trial (same source component0, four new pair occurrences).
for rr0 in json.load(open(OUT/'ambient-directional-guard-6-0.2-strict0830-self-sheet0730.json'))['rows']:
 if 'part'in rr0:
  for k0 in ['nonadjacent','shared']:
   for i,j in rr0[k0]['addedPairs']:riskF.extend([partF[rr0['part']][i],partF[rr0['part']][j]])
 else:
  for i,j in rr0['addedPairs']:riskF.extend([partF[rr0['pair'][0]][i],partF[rr0['pair'][1]][j]])
riskF=np.unique(np.asarray(riskF,dtype=np.uint32),axis=0);print('fixed chord-risk faces',len(riskF),mark(cur,riskF),flush=True)
# Additional material-direction constraint relative to prior source.
# A triangle can satisfy three edge and area tests while a different
# direction stretches/compresses. Preserve all previously in-band directions.
T0=rest[Ffull];aa0=T0[:,1]-T0[:,0];bb0=T0[:,2]-T0[:,0];La=N(aa0);unit=aa0/np.maximum(La[:,None],1e-30);along=np.einsum('ij,ij->i',bb0,unit);height=N(np.cross(aa0,bb0))/np.maximum(La,1e-30);valid=(La>1e-8)&(height>1e-8)
def direction(v):
 t=v[Ffull];a=t[:,1]-t[:,0];b=t[:,2]-t[:,0];u=a/np.maximum(La[:,None],1e-30);w=(b-u*along[:,None])/np.maximum(height[:,None],1e-30);s=np.linalg.svd(np.stack([u,w],axis=2),compute_uv=False);return s
d0=direction(cur);oldDir=((d0[:,0]>2)|(d0[:,1]<.5))&valid
# lock only newly risky triangles as their grid cells, no reassignment.
print('prior directional diagnostic',int(oldDir.sum()),flush=True)
print('fixed + reserve',int(fixedGrid.sum()),'free',int(n-fixedGrid.sum()),flush=True)
# Graph Laplacian on grid, plus sparse data-fit term.
nodes=np.arange(n).reshape(tuple(sh));A0=[];B0=[]
for ax in range(3):
 a=np.take(nodes,np.arange(sh[ax]-1),axis=ax).ravel();b=np.take(nodes,np.arange(1,sh[ax]),axis=ax).ravel();A0.append(a);B0.append(b)
a=np.concatenate(A0);b=np.concatenate(B0);deg=np.bincount(np.r_[a,b],minlength=n);L=coo_matrix((np.r_[-np.ones(2*len(a)),deg],(np.r_[a,b,np.arange(n)],np.r_[b,a,np.arange(n)])),shape=(n,n)).tocsr()
Mat=M.T@diags(weights)@M+.035*L+diags(np.full(n,.0004));rhs=M.T@(weights[:,None]*tar)
details=[];chosen=None
for it in range(16):
 free=np.flatnonzero(fixedGrid==0);print('solve',it,'free',len(free),flush=True)
 if not len(free):break
 z=np.zeros((n,3));z[free]=spsolve(Mat[free][:,free].tocsc(),rhs[free]);edgeGrad=N(z[a]-z[b]).max()/h;scale=min(1.,.20/(np.sqrt(3)*max(edgeGrad,1e-10)));z*=scale
 v=cur.copy();v[ids]+=M@z;v=(v*S).astype('<f4').astype(float)/S;assert np.array_equal(v[fixed],cur[fixed]);e,aa=ratios(v);be=(e<.5)|(e>2);bf=(aa<.5)|(aa>2);vv=direction(v);dBad=((vv[:,0]>2)|(vv[:,1]<.5))&valid;newDir=dBad&~oldDir;print('directional',int(dBad.sum()),'new',int(newDir.sum()),'removed',int((oldDir&~dBad).sum()),flush=True);print('shape',int(be.sum()),int(bf.sum()),'maxDisp',float(N(v-cur).max()),'global-Lipschitz-bound',float(np.sqrt(3)*edgeGrad*scale),flush=True)
 details.append({'iteration':it,'free':len(free),'fixedNodes':int(fixedGrid.sum()),'badEdges':int(be.sum()),'badFaces':int(bf.sum()),'newDirectional':int(newDir.sum()),'removedDirectional':int((oldDir&~dBad).sum()),'maxIncrementMm':float(N(v-cur).max()),'ambientLipschitzBound':float(np.sqrt(3)*edgeGrad*scale),'scale':scale})
 if not be.any() and not bf.any() and not newDir.any():
  chosen=(v,z);break
 old=int(fixedGrid.sum());mark_v(np.r_[E[be].ravel(),Ffull[bf|newDir].ravel()]);print('reserve newly fixed',int(fixedGrid.sum())-old,flush=True)
 if int(fixedGrid.sum())==old:break
if chosen is None:
 # no acceptance from partial result; preserve failure metrics
 out={'scope':__doc__,'grid':sh.tolist(),'mode':mode,'h':h,'amp':amp,'obstacles':obstacles,'iterations':details,'acceptedShape':False,'releaseReady':False}
else:
 v,z=chosen;data={'v59Lat':v[:nlat],'v58Serratus':v[nlat:]};q=(v*S).astype('<f4');I=np.flatnonzero(np.any(q!=orig,1));p=OUT/f'ambient-directional-guard2-{h:g}-{amp:g}-{mode}0830.npz';np.savez_compressed(p,index=I.astype('<u4'),position=q[I],latCount=nlat);np.savez_compressed(OUT/f'ambient-directional-guard2-{h:g}-{amp:g}-{mode}-grid0830.npz',origin=org,gridShape=sh,spacing=h,displacement=z,fixed=fixedGrid)
 result={k:metrics(meshes[k][0],meshes[k][1],data[k],meshes[k][4])for k in data}
 out={'scope':__doc__,'grid':sh.tolist(),'mode':mode,'h':h,'amp':amp,'obstacles':obstacles,'iterations':details,'acceptedShape':all(not x['edgeBad'] and not x['faceBad']and all(.95<=u<=1.05 for u in x['volumes'].values())for x in result.values()),'shape':result,'candidateSHA':H(p.read_bytes()),'file':p.name,'visual':visual(data),'affected':int(np.any(v!=cur,1).sum()),'rootMeanErrorBefore':float(N(cur-rest)[rootmask].mean()),'rootMeanErrorAfter':float(N(v-rest)[rootmask].mean()),'releaseReady':False}
print(json.dumps(out,indent=2),flush=True);(OUT/f'ambient-directional-guard2-{h:g}-{amp:g}-{mode}0830.json').write_text(json.dumps(out,indent=2))
