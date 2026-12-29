"""Source-supported ray attribution for actual confirmed exposed-bone pixels.
Compare nearest native source-correspondent stock rest point and source ray
from the *same* bone point in neutral coordinates, with the original view
transported by that bone. No anatomical coverage is inferred for rays with
no source hit; position corrections are research targets only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
R=Path('research');D=Path('../../work0800/results');O=Path('../results');Q=Path('../../work0730/results')
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
w=np.load(D/'visual-layer-witness0800.npz');names=w['names'];res0=json.load(open(D/'visual-layer0800.json'))
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def nr(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
lf=nr('faces').reshape(-1,3).astype(int);lat=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');serr=q['positionsF32'];G=q['faces'].astype(int);orig=np.r_[lat,serr];nlat=len(lat);a=Q/'combined-serr-self0730.npz';assert H(a.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';patch=np.load(a);cur=orig.copy();cur[patch['index']]=patch['position'];cur=cur.astype(float)/S
idx=nr('sourceIndex');pins=idx[nr('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
cLat=np.zeros(len(lat),bool);cLat[list(fixed)]=True;cS=q['classes']!=0
meshes={'v59Lat':(nr('sourceFloat32').astype(float)/S,lf,cur[:nlat],cLat,labels),'v58Serratus':(q['restF32'].astype(float)/S,G,cur[nlat:],cS,np.zeros(len(serr),int))}
rig=json.load(open(O/'rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def bary(x,t):
 v=np.linalg.lstsq((t[1:]-t[0]).T,x-t[0],rcond=None)[0];return np.r_[1-v.sum(),v]
def locator(X,F):
 p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));c=vtk.vtkCellArray();conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();c.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));po=vtk.vtkPolyData();po.SetPoints(p);po.SetPolys(c);l=vtk.vtkStaticCellLocator();l.SetDataSet(po);l.BuildLocator();return l
LOC={k:locator(v[0],v[1])for k,v in meshes.items()}
def get_rays(X,F,d):
 x=np.cross([0,1,0],d);x/=N(x);y=np.cross(d,x);P=np.c_[X@x,X@y,X@d];t=P[F];cen=t[:,:,:2].mean(1);rad=N(t[:,:,:2]-cen[:,None]).max(1);bins=np.frexp(np.maximum(rad,1e-12))[1];out=[]
 for b in np.unique(bins):
  ids=np.flatnonzero(bins==b);out.append((ids,cKDTree(cen[ids]),float(rad[ids].max())))
 return x,y,t,cen,rad,out
def hits(ray,x0,d):
 x,y,t,cen,rad,trees=ray;p=np.array([x0@x,x0@y,x0@d]);ii=[]
 for inds,tree,ru in trees:
  ids=inds[np.asarray(tree.query_ball_point(p[:2],ru+1e-9),int)];ok=N(cen[ids]-p[:2])<=rad[ids]+1e-9;ii.extend(ids[ok].tolist())
 if not ii:return []
 ii=np.asarray(ii,int);a=t[ii];e=a[:,1,:2]-a[:,0,:2];f=a[:,2,:2]-a[:,0,:2];delta=p[:2]-a[:,0,:2];den=e[:,0]*f[:,1]-e[:,1]*f[:,0];valid=abs(den)>1e-12
 with np.errstate(divide='ignore',invalid='ignore'):
  w1=(delta[:,0]*f[:,1]-delta[:,1]*f[:,0])/den;w2=(e[:,0]*delta[:,1]-e[:,1]*delta[:,0])/den;w0=1-w1-w2;z=w0*a[:,0,2]+w1*a[:,1,2]+w2*a[:,2,2]-p[2]
 sel=valid&(w0>=-1e-9)&(w1>=-1e-9)&(w2>=-1e-9)&(z>=-1e-6)&(z<=60+1e-7)
 return [(int(i),np.array([a,b,c]),float(d))for i,a,b,c,d in zip(ii[sel],w0[sel],w1[sel],w2[sel],z[sel])]
rows=[];saved={}
for view in ['lateral','oblique']:
 cam=next(x['camera']for x in res0['rows']if x['view']==view);yaw=cam['yaw'];pitch=cam['pitch'];d=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);vx=np.cross([0,1,0],d);vx/=N(vx);vy=np.cross(d,vx)
 for mus in meshes:
  X,F,Y,fix,lab=meshes[mus];sel=np.flatnonzero(w[view+'-priorID']==list(names).index(mus));loc=LOC[mus];cache={}
  for i in sel:
   bone=str(names[w[view+'-boneID'][i]]);r=rig.get(bone,identity);rot=Rotation.from_quat(r['q']);dr=rot.inv().apply(d);Brest=w[view+'-boneRest'][i]/S;Bpose=w[view+'-bonePose'][i]/S
   sr=w[view+'-stockRest'][i]/S;sp=w[view+'-stockPose'][i]/S
   near=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);dist=vtk.reference(0.);loc.FindClosestPoint(sr,near,ci,si,dist);fid=int(ci);f0=F[fid];wa=bary(np.asarray(near),X[f0]);match=float(np.sqrt(float(dist)));cor=wa@Y[f0];de=cor-sp
   key=(bone if bone in rig else 'static')
   if key not in cache:cache[key]=get_rays(X,F,dr)
   hit=hits(cache[key],Brest,dr);row={'view':view,'index':int(i),'pixel':w[view+'-pixel'][i].tolist(),'muscle':mus,'bone':bone,'interior':bool(w[view+'-interior'][i]),'stockSourceMatchMm':match,'nearestNativeFace':fid,'nearestNativeBary':wa.tolist(),'nativePointRelativeStockMm':float(N(de)),'nativeScreenRelativeStockMm':float(np.hypot(de@vx,de@vy)),'nativeAlongViewRelativeStockMm':float(de@d),'rayCrossings':len(hit),'sourceRaySupported':bool(hit)}
   if hit:
    # Closest source exact triangle from the original visible stock source
    # material, among source ray crossings, not a silhouette-only target.
    first=min(hit,key=lambda t:t[2]);outer=max(hit,key=lambda t:t[2]);chosen=min(hit,key=lambda t:N(t[1]@X[F[t[0]]]-sr))
    j,b,dep=chosen;f=F[j];p0=b@X[f];p1=b@Y[f];desired=Bpose+dep*d;delta=desired-p1
    assert N(p0-(Brest+dep*dr))<.0002
    row.update({'sourceFirstDepthMm':first[2],'sourceOuterDepthMm':outer[2],'sourceChosenDepthMm':dep,'sourceRayFace':j,'sourceRayBary':b.tolist(),'sourceRaySheet':int(lab[f[0]]),'sourceRayFixedFraction':float(b@fix[f]),'sourceRayStockRestDistanceMm':float(N(p0-sr)),'currentRayPointRelativeBoneMm':float((p1-Bpose)@d),'targetDeltaMm':float(N(delta)),'targetScreenDeltaMm':float(np.hypot(delta@vx,delta@vy)),'targetDepthDeltaMm':float(delta@d),'target':desired.tolist(),'candidatePoint':p1.tolist()})
   rows.append(row)
summary=[]
from collections import Counter
for view in ['lateral','oblique']:
 for mus in meshes:
  z=[r for r in rows if r['view']==view and r['muscle']==mus];a=[r for r in z if r['sourceRaySupported']];b=[r for r in a if r['sourceRayChosenDepthMm']<=25] if False else [r for r in a if r['sourceChosenDepthMm']<=25]
  c=[r for r in b if r['sourceRayStockRestDistanceMm']<=15 and r['sourceRayFixedFraction']<.99]
  def quant(x,key):return np.quantile([r[key]for r in x],[0,.1,.5,.9,1]).tolist()if x else []
  s={'view':view,'muscle':mus,'count':len(z),'nearestSourceMatchMm':quant(z,'stockSourceMatchMm'),'raySupported':len(a),'supportedWithin25mm':len(b),'targetEligible':len(c),'eligibleBones':dict(Counter(r['bone']for r in c)),'eligibleSheets':dict(Counter(str(r['sourceRaySheet'])for r in c)),'targetDeltaMm':quant(c,'targetDeltaMm'),'targetScreenMm':quant(c,'targetScreenDeltaMm'),'sourceDepthMm':quant(c,'sourceChosenDepthMm'),'sourceStockRestMm':quant(c,'sourceRayStockRestDistanceMm')};summary.append(s);print(json.dumps(s),flush=True)
out={'scope':__doc__,'rows':rows,'summary':summary,'releaseReady':False};(D/'source-witness0800.json').write_text(json.dumps(out,indent=2))
