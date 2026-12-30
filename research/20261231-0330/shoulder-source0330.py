"""Same-body shoulder gap provenance at measured 30/60° p90.
Actual raw RGB coarse beige masks (not semantic GPU pixels) compared to a
CPU orthographic depth calculation on exact atlas/stock/native meshes.
Original bone-local camera ray mapped to immutable rest source. This is
source-supported ray evidence, not proof of anatomical tissue coverage."""
from pathlib import Path
import numpy as np,json,hashlib,collections,time
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from PIL import Image,ImageDraw
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
D=Path('work0330');R=Path('/tmp/stock-trap0330');A=D/'payload';OUT=D/'results';IMG=Path('work0300/actual-coupled');S=.00555
H=lambda b:hashlib.sha256(b).hexdigest();sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];rr=json.load(open(IMG/'receipt.json'));assert rr['complete'];m=json.load(open(A/'trap-compare-manifest.json'));F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');assert H(F.tobytes())==m['facesSHA']and H(X.tobytes())==m['sourceRestSHA']and H(C.tobytes())==m['classesSHA']
atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']}
def rd(d,q,t):b=(d/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,3)
def basis(c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);return x,y,z
def project(V,c):
 x,y,z=basis(c);v=V-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
def raster(V,F,roi,c):
 V=project(V,c);x0,y0,x1,y1=roi;D=np.full((y1-y0,x1-x0),-np.inf);I=np.full(D.shape,-1,int);B=np.zeros(D.shape+(3,),float);T=V[F];lo=np.floor(T[:,:,:2].min(1)).astype(int);hi=np.ceil(T[:,:,:2].max(1)).astype(int);ok=np.flatnonzero((lo[:,0]<x1)&(lo[:,1]<y1)&(hi[:,0]>=x0)&(hi[:,1]>=y0))
 for i in ok:
  u,v=T[i,0],T[i,1];w=T[i,2];a=v-u;b=w-u;den=a[0]*b[1]-a[1]*b[0]
  if den==0:continue
  L=np.maximum(lo[i],[x0,y0]);H0=np.minimum(hi[i],[x1-1,y1-1])
  if np.any(L>H0):continue
  yy,xx=np.mgrid[L[1]:H0[1]+1,L[0]:H0[0]+1];dx=xx+.5-u[0];dy=yy+.5-u[1];s=(dx*b[1]-dy*b[0])/den;t=(a[0]*dy-a[1]*dx)/den;ins=(s>=-1e-12)&(t>=-1e-12)&(s+t<=1+1e-12);d=u[2]+s*a[2]+t*b[2];Y=yy-y0;X0=xx-x0;good=ins&(d>D[Y,X0]);yy0,xx0=Y[good],X0[good];D[yy0,xx0]=d[good];I[yy0,xx0]=i;B[yy0,xx0]=np.c_[1-s[good]-t[good],s[good],t[good]]
 return I,D,B
boneIds={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'}
def read_bone(k):
 raw=(Path('/tmp/atlas0530')/(boneIds[k]+'.stl')).read_bytes();assert H(raw)==ids[boneIds[k]]['sha256'];n=int.from_bytes(raw[80:84],'little');assert len(raw)==84+50*n
 dtype=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dtype=dtype,offset=84,count=n)['v'].astype(float).reshape(-1,3)
 p=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];return p,np.arange(len(p)).reshape(-1,3)
def trans(v,b):return Rotation.from_quat(b['q']).apply(v-np.array(b['rest'])/S)+np.array(b['p'])/S
def inv(v,b):return Rotation.from_quat(b['q']).inv().apply(v-np.array(b['p'])/S)+np.array(b['rest'])/S
bone={k:read_bone(k)for k in boneIds}
# Rest stock muscle source plus exact historical trap source. Store both sets;
# source rays intersect the actual same anatomical source, not deformed stock mask.
src={p['id']:(rd(R/'reference',p['files']['rest'],'<f4').astype(float)/S,rd(R/'reference',p['files']['faces'],'<u4'))for p in sr['source']};src['v59TrapUpper']=(X,F)
# Direct projected ray intersection: projection centroids plus max-radius
# kd-tree prefilter which cannot exclude an enclosing projected triangle.
class Rays:
 def __init__(self,V,F,d):
  self.F=F;self.V=V;self.d=d
  q=np.array([0.,1.,0.]) if abs(d[1])<.9 else np.array([1.,0.,0.]);x=np.cross(q,d);x/=np.linalg.norm(x);y=np.cross(d,x);self.M=np.stack((x,y,d),axis=1)
  vv=V@self.M;T=vv[F];self.T=T;self.lo=T[:,:,:2].min(1);self.hi=T[:,:,:2].max(1);cent=T[:,:,:2].mean(1);self.tree=cKDTree(cent);self.rad=np.linalg.norm(T[:,:,:2]-cent[:,None],axis=2).max(initial=0)+1e-9
 def trace(self,point,limit=60):
  p=point@self.M;ids=np.asarray(self.tree.query_ball_point(p[:2],self.rad),int);ids=ids[((self.lo[ids]<=p[:2]+1e-10)&(self.hi[ids]>=p[:2]-1e-10)).all(1)]
  if not len(ids):return []
  T=self.T[ids];a=T[:,1]-T[:,0];b=T[:,2]-T[:,0];u=p[:2]-T[:,0,:2];det=a[:,0]*b[:,1]-a[:,1]*b[:,0];ok=np.abs(det)>1e-14;s=np.divide(u[:,0]*b[:,1]-u[:,1]*b[:,0],det,out=np.zeros_like(det),where=ok);t=np.divide(a[:,0]*u[:,1]-a[:,1]*u[:,0],det,out=np.zeros_like(det),where=ok);z=T[:,0,2]+s*a[:,2]+t*b[:,2]-p[2];ok&=(s>=-1e-10)&(t>=-1e-10)&(s+t<=1+1e-10)&(z>1e-5)&(z<=limit)
  return sorted([(float(q),int(i),[float(1-u-v),float(u),float(v)]) for q,i,u,v in zip(z[ok],ids[ok],s[ok],t[ok])],key=lambda z:z[0])
def locator(V,F):
 p=vtk.vtkPolyData();q=vtk.vtkPoints();q.SetData(numpy_to_vtk(V,deep=True));p.SetPoints(q);cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(cells);l=vtk.vtkStaticCellLocator();l.SetDataSet(p);l.BuildLocator();return p,l
trapPoly,trapLoc=locator(X,F)
def vtkfirst(p,d,lim=60):
 t=vtk.reference(0.);sub=vtk.reference(0);cell=vtk.reference(0);q=[0.,0.,0.];uv=[0.,0.,0.];ok=trapLoc.IntersectWithLine((p+d*1e-5).tolist(),(p+d*lim).tolist(),1e-9,t,q,uv,sub,cell)
 return float(np.dot(np.asarray(q)-p,d))if ok else None
def beige(im):
 r,g,b=np.moveaxis(im[:,:,:3].astype(float),-1,0);return (r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60)
roi=(320,155,450,235);wide=(290,100,520,300);rows=[];witnesses=[];targets=[];coverage=[];cache={}
for j in [0,3,6,9]:
 a=rr['frames'][j]['angle'];yaw=rr['frames'][j]['yaw'];c=rr['frames'][j]['camera'];rg=rr['frames'][j]['bones'];pose=next(x for x in sr['poses']if x['angle']==a)
 assert rg==pose['meta']['bones'];assert rr['frames'][j+1]['camera']==c and rr['frames'][j+1]['bones']==rg
 # orthographic bone and all 17 muscle layers, stock then historical trap
 layers=[];names=[];verts={}
 for k,(vx,ff) in bone.items():
  vv=trans(vx,rg[k]);names.append(k);verts[k]=(vv,ff);layers.append(raster(vv*S,ff,roi,c))
 for p in sr['source']:
  k=p['id'];vv=rd(R,pose['files'][k],'<f4');ff=rd(R/'reference',p['files']['faces'],'<u4');names.append(k);verts[k]=(vv.astype(float)/S,ff);layers.append(raster(vv,ff,roi,c))
 trapIndex=names.index('v59TrapUpper');hv=np.fromfile(A/f'trap-{a:g}.f32','<f4').reshape(-1,3);assert H(hv.tobytes())==next(z['positionSHA']for z in m['rows']if z['angle']==a)
 hist=raster(hv,F,roi,c);allD=np.stack([q[1]for q in layers]);stockID=np.argmax(allD,axis=0);stockValid=np.isfinite(allD.max(0));allD[trapIndex]=hist[1];histID=np.argmax(allD,axis=0);histValid=np.isfinite(allD.max(0))
 stockB=(stockID<3)&stockValid;histB=(histID<3)&histValid;newB=histB&~stockB
 ims=[]
 for i in [j,j+1]:
  q=np.array(Image.open(IMG/f'trap-compare-{i}.png').convert('RGBA'));assert H(q[::-1].tobytes())==rr['frames'][i]['capture']['sha'];ims.append(q[roi[1]:roi[3],roi[0]:roi[2]])
 masks=[beige(q)for q in ims];maskNew=masks[1]&~masks[0]
 row={'angle':a,'yaw':yaw,'roi':roi,'actualStockBeige':int(masks[0].sum()),'actualHistoricalBeige':int(masks[1].sum()),'actualNewBeige':int(maskNew.sum()),'actualRemovedBeige':int((masks[0]&~masks[1]).sum()),'cpuStockBone':int(stockB.sum()),'cpuHistoricalBone':int(histB.sum()),'cpuNewBone':int(newB.sum()),'cpuStockByBone':{k:int(((stockID==i)&stockB).sum())for i,k in enumerate(names[:3])},'cpuHistByBone':{k:int(((histID==i)&histB).sum())for i,k in enumerate(names[:3])},'newByBone':{k:int(((histID==i)&newB).sum())for i,k in enumerate(names[:3])},'newPreviousLayer':dict(collections.Counter(names[i]for i in stockID[newB])),'newMaskOverlap':int((newB&maskNew).sum())}
 for label,cp,mask in [('stock',stockB,masks[0]),('hist',histB,masks[1])]:
  row[label+'Precision']=float((cp&mask).sum()/max(cp.sum(),1));row[label+'Recall']=float((cp&mask).sum()/max(mask.sum(),1))
 print('COMPOSITE',row,flush=True)
 # all newly exposed CPU bone points whose nearest stock layer had upper trap. 
 # Use separate filtering of actual beige support, never count mask false positive as proof.
 rrays=[]
 for iy,ix in np.argwhere(newB):
  k=names[int(histID[iy,ix])];bi=names.index(k);fi=int(layers[bi][0][iy,ix]);bb=layers[bi][2][iy,ix];p=np.sum(verts[k][0][verts[k][1][fi]]*bb[:,None],axis=0);p0=inv(p,rg[k]);direction=Rotation.from_quat(rg[k]['q']).inv().apply(basis(c)[2]);key=(a,yaw,k)
  if key not in cache:cache[key]=Rays(X,F,direction)
  hits=cache[key].trace(p0);vh=vtkfirst(p0,direction)
  match=(not hits)==(vh is None);delta=None if not hits or vh is None else abs(hits[0][0]-vh)
  row0={'angle':a,'yaw':yaw,'pixel':[int(iy+roi[1]),int(ix+roi[0])],'bone':k,'boneTriangle':fi,'boneBary':bb.tolist(),'pointMm':p.tolist(),'sourceBonePointMm':p0.tolist(),'sourceDirection':direction.tolist(),'actualNewBeige':bool(maskNew[iy,ix]),'priorLayer':names[int(stockID[iy,ix])],'sourceTrapCrossings':len(hits),'sourceFirstMm':None,'vtkFirstMm':vh,'vtkLabelMatch':bool(match),'vtkDistanceErrorMm':delta}
  if hits:
   d,ti,b=hits[0];b=np.array(b);sourcePt=np.sum(X[F[ti]]*b[:,None],axis=0);target=trans(sourcePt,rg[k]);cur=np.sum(hv[F[ti]].astype(float)/S*b[:,None],axis=0);row0.update(sourceFirstMm=d,sourceTriangle=int(ti),sourceBary=b.tolist(),sourceOwners=C[F[ti]].tolist(),sourcePointMm=sourcePt.tolist(),transportTargetMm=target.tolist(),currentPointMm=cur.tolist(),targetDisplacementMm=float(np.linalg.norm(target-cur)),cameraDepthDifferenceMm=float(np.dot(target-cur,basis(c)[2])))
  rrays.append(row0)
 # Store source-target support; camera270 may not have any new bone.
 row['raySummary']={}
 for k in names[:3]:
  w=[x for x in rrays if x['bone']==k];hit=[x for x in w if x['sourceTrapCrossings']];local=[x for x in hit if x['sourceFirstMm']<=20 and all(v==0 for v in x['sourceOwners'])];supported=[x for x in local if x['actualNewBeige']]
  row['raySummary'][k]={'count':len(w),'sourceSupported60mm':len(hit),'sourceSupported20mm':sum(x['sourceFirstMm']<=20 for x in hit),'fullyFree20mm':len(local),'actualBeigeFullyFree20mm':len(supported),'vtkLabelMatches':sum(x['vtkLabelMatch']for x in w),'vtkMaxFirstDistanceErrorMm':max((x['vtkDistanceErrorMm']for x in hit if x['vtkDistanceErrorMm'] is not None),default=0.),'medianTargetDisplacementMm':float(np.median([x['targetDisplacementMm']for x in hit]))if hit else None}
  if supported:
   targets.extend(supported)
 print('RAYS',a,yaw,row['raySummary'],flush=True)
 rows.append(row);witnesses.extend(rrays)
 # overlay CPU newly visible bone in cyan; source-supported short free rays yellow
 z=ims[1][:,:,:3].copy();z[newB]=(z[newB]*.45+np.array([0,190,210])*.55).astype('u1')
 for q in rrays:
  if q['sourceTrapCrossings']and q['sourceFirstMm']<=20 and all(x==0 for x in q['sourceOwners']):z[q['pixel'][0]-roi[1],q['pixel'][1]-roi[0]]=[255,220,0]
 Image.fromarray(z).resize(((roi[2]-roi[0])*3,(roi[3]-roi[1])*3)).save(OUT/f'gap-attribution-{a}-{yaw}.png')
 # source-neutral ray comparison of other muscles for newly exposed points (source support may involve another structure).
 for k in names[:3]:
  ww=[x for x in rrays if x['bone']==k]
  if not ww:continue
  d=np.asarray(ww[0]['sourceDirection']);p0=np.array([x['sourceBonePointMm']for x in ww]);best=np.full(len(ww),np.inf);which=np.full(len(ww),'',dtype='<U32')
  for name,(v,g)in src.items():
   ray=Rays(v,g,d)
   for ii,p in enumerate(p0):
    h=ray.trace(p)
    if h and h[0][0]<best[ii]:best[ii]=h[0][0];which[ii]=name
  rr0={'angle':a,'yaw':yaw,'bone':k,'anyMuscleWithin60':int(np.isfinite(best).sum()),'anyMuscleWithin20':int((best<=20).sum()),'firstMuscleCounts':dict(collections.Counter(which[np.isfinite(best)].tolist())),'firstMuscleWithin20Counts':dict(collections.Counter(which[best<=20].tolist()))}
  coverage.append(rr0);print('SOURCE ALL',rr0,flush=True)
(OUT/'shoulder-source0330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'allSourceMuscleRayCoverage':coverage,'witnesses':witnesses,'targetCount':len(targets),'releaseReady':False},indent=2))
(OUT/'shoulder-targets0330.json').write_text(json.dumps({'scope':'Source ray candidates from 30/60 actual same-body; fully free source triangles intersect within20mm with actual coarse beige support. Not pins or measured anatomy.','rows':targets,'releaseReady':False},indent=2))
