"""Ray/triangle diagnostic of source-projection loss and bone occlusion in the actual 90-proxy view.
Source geometry/posed common muscle arrays preserved. No clinical or attachment change."""
import pathlib as P, numpy as np, json, hashlib, re, collections
from PIL import Image
from scipy.ndimage import binary_erosion, binary_fill_holes, binary_closing, label
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
ROOT=P.Path('/tmp/gap1030');ROOT=next(f.parent for f in ROOT.rglob('receipt.json'))
OUT=P.Path('test-results/v077-gap-ray-1030');OUT.mkdir(parents=True,exist_ok=True)
A=P.Path('/tmp/upper-limb-atlas');R=json.load(open(ROOT/'receipt.json'));assert R['complete']
def hashb(b):return hashlib.sha256(b).hexdigest()
def load_file(s,dtype):
 b=(ROOT/s['path']).read_bytes();assert hashb(b)==s['sha'] and len(b)==s['bytes'];return np.frombuffer(b,dtype).copy()
def image(tag,mode):
 p=ROOT/f'{tag}-{mode}.png';return np.asarray(Image.open(p).convert('RGB'),dtype=np.int16)
def mask(img,g):
 i={'pec':0,'bone':1,'lat':2}[g];v=img[:,:,i];return (v>=50)&((v-np.delete(img,i,axis=2).max(2))>=40)
def world(x):
 return np.column_stack((-(x[:,0]+14)*.00555,1.70+(x[:,2]-1341)*.00555,(x[:,1]+72)*.00555+.08))
def rawstl(n):
 b=(A/n).read_bytes();ntri=int.from_bytes(b[80:84],'little');assert len(b)==84+50*ntri
 dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('a','<u2')])
 return np.frombuffer(b,dtype=dt,offset=84,count=ntri)['v'].astype(float).reshape(-1,3)
def compact(v,origin=None):
 loc=v if origin is None else v-origin
 k=np.floor(loc*50000+.5).astype(np.int64);_,first,inv=np.unique(k,axis=0,return_index=True,return_inverse=True)
 verts=loc[first].astype('<f4').astype(float);F=inv.reshape(-1,3)
 ok=(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,2]!=F[:,0]);F=F[ok]
 if origin is None:
  ok2=np.linalg.norm(np.cross(verts[F[:,1]]-verts[F[:,0]],verts[F[:,2]]-verts[F[:,0]]),axis=1)>1e-12;F=F[ok2]
 return verts,F
def project(v,pv,w,h):
 x=np.c_[v,np.ones(len(v))]@pv.T;x=x[:,:3]/x[:,3,None];return np.column_stack(((x[:,0]*.5+.5)*w,(.5-x[:,1]*.5)*h,x[:,2]))
def poly(v,F):
 pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True))
 arr=vtk.vtkCellArray();n=np.empty((len(F),4),dtype=np.int64);n[:,0]=3;n[:,1:]=F
 arr.SetCells(len(F),numpy_to_vtkIdTypeArray(n.ravel(),deep=True))
 p=vtk.vtkPolyData();p.SetPoints(pts);p.SetPolys(arr);return p
class ScreenMesh:
 def __init__(self,id,V,F,pv,w,h,rest=None,weights=None):
  self.id=id;self.V=V;self.F=F;self.rest=V if rest is None else rest;self.weights=weights
  T=project(V,pv,w,h)[F];self.A=T[:,0];self.B=T[:,1]-T[:,0];self.C=T[:,2]-T[:,0];self.det=self.B[:,0]*self.C[:,1]-self.B[:,1]*self.C[:,0];self.lo=T[:,:,:2].min(1);self.hi=T[:,:,:2].max(1);self.bounds=(self.lo.min(0),self.hi.max(0));self.distance={}
 def hit(self,x,y):
  if x<self.bounds[0][0] or y<self.bounds[0][1] or x>self.bounds[1][0] or y>self.bounds[1][1]:return None
  ix=np.flatnonzero((self.lo[:,0]<=x)&(self.hi[:,0]>=x)&(self.lo[:,1]<=y)&(self.hi[:,1]>=y)&(abs(self.det)>1e-12))
  if len(ix)==0:return None
  dx=x-self.A[ix,0];dy=y-self.A[ix,1];u=(dx*self.C[ix,1]-dy*self.C[ix,0])/self.det[ix];v=(self.B[ix,0]*dy-self.B[ix,1]*dx)/self.det[ix]
  ok=(u>=-1e-6)&(v>=-1e-6)&(u+v<=1+1e-6)
  if not ok.any():return None
  ix,u,v=ix[ok],u[ok],v[ok];z=self.A[ix,2]+u*self.B[ix,2]+v*self.C[ix,2];j=int(np.argmin(z));face=int(ix[j]);bar=np.array([1-u[j]-v[j],u[j],v[j]])
  return {'mesh':self,'face':face,'bary':bar,'depth':float(z[j]),'point':bar@self.V[self.F[face]],'restPoint':bar@self.rest[self.F[face]]}
 def signed(self,p,rest=False):
  if rest not in self.distance:
   d=vtk.vtkImplicitPolyDataDistance();d.SetInput(poly(self.rest if rest else self.V,self.F));self.distance[rest]=d
  return float(self.distance[rest].EvaluateFunction(p)/.00555)
def first(meshes,x,y):
 hits=[h for m in meshes if (h:=m.hit(x,y)) is not None]
 return min(hits,key=lambda x:x['depth']) if hits else None
fr=next(x for x in R['frames']if x['pose']['tag']=='plane90');neutral=next(x for x in R['frames']if x['pose']['tag']=='neutral')
pv=np.array(fr['prep']['pv']).reshape(4,4,order='F');assert np.array_equal(pv,np.array(neutral['prep']['pv']).reshape(4,4,order='F'))
w,h=fr['prep']['camera']['w'],fr['prep']['camera']['h']
groups={'pec':[],'lat':[]};restgroups={'pec':[],'lat':[]}
for row in fr['pose']['targetRows']:
 v=load_file(row['positions'],'<f4').reshape(-1,3).astype(float);rest=load_file(row['rest'],'<f4').reshape(-1,3).astype(float);F=load_file(row['faces'],'<u4').reshape(-1,3).astype(int);weights=load_file(row['weights'],'<f4')
 group='lat' if row['id']=='v59Lat' else 'pec';groups[group].append(ScreenMesh(row['id'],v,F,pv,w,h,rest,weights));restgroups[group].append(ScreenMesh(row['id'],rest,F,pv,w,h,rest,weights))
# Reconstruct visible right scapula/clavicle/humerus and static ribs/sternum/cartilage/spine from original locked atlas, same source grid and rigid bed.
bones=[]
for k,num in [('scapula',13395),('clavicle',13322),('humerus',23130)]:
 b=fr['prep']['bones'][k];v,F=compact(world(rawstl(f'FMA{num}.stl')),np.array(b['rest']));rest=v+np.array(b['rest']);now=Rotation.from_quat(b['q']).apply(v)+np.array(b['p']);bones.append(ScreenMesh(k,now,F,pv,w,h,rest))
html=P.Path('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
for e in manifest:
 if e['group'] not in ('ribs','sternum','cartilage','spine','discs') or re.match(r'^C[1-7]$|^discC',e['id']):continue
 if e['id'] in ('cartilageR','cartilageL'):continue
 raw=world(rawstl(e['file']));v,F=compact(raw);bones.append(ScreenMesh(e['id'],v,F,pv,w,h,v))
print('BONE_MESHES',len(bones),sum(len(x.F)for x in bones),flush=True)
bone=mask(image('plane90','full'),'bone')
rng=np.random.default_rng(1030);rows=[];summaries=[]
def sample(m,limit=420):
 y,x=np.nonzero(m)
 if len(x)>limit:
  ix=np.sort(rng.choice(len(x),limit,replace=False));x=x[ix];y=y[ix]
 return zip(x.tolist(),y.tolist())
for group in ('pec','lat'):
 solo=mask(image('plane90','solo-'+group),group);vis=mask(image('plane90','full'),group);raw=mask(image('neutral','raw-'+group),group);common=mask(image('neutral','common-'+group),group)
 # Common-rest interior reduces antialiased and quantisation ambiguity.
 source=binary_erosion(raw&common,iterations=2);boneSafe=binary_erosion(bone,iterations=1)
 visibleHole=binary_fill_holes(binary_closing(vis,iterations=1))&~vis
 print('VISIBLE_HOLE',group,json.dumps({'total':int(visibleHole.sum()),'boneAndSolo':int((visibleHole&bone&solo).sum()),'otherAndSolo':int((visibleHole&~bone&solo).sum()),'outsideSolo':int((visibleHole&~solo).sum())}),flush=True)
 classes={'occluded':boneSafe&source&binary_erosion(solo,iterations=1),'projectionLoss':boneSafe&source&~binary_closing(solo,iterations=1),'hole':boneSafe&binary_fill_holes(binary_closing(solo,iterations=2))&~solo,'visibleHoleBone':visibleHole&boneSafe&solo}
 for mode,mm in classes.items():
  rr=[]
  for x,y in sample(mm):
   xx,yy=x+.5,y+.5;hitBone=first(bones,xx,yy);m=first(groups[group],xx,yy);old=first(restgroups[group],xx,yy)
   row={'group':group,'mode':mode,'pixel':[x,y],'bone':hitBone['mesh'].id if hitBone else None,'boneDepth':hitBone['depth'] if hitBone else None,'targetHit':m is not None,'restHit':old is not None}
   selected=m if mode in ('occluded','visibleHoleBone') else old
   if selected:
    name=selected['mesh'].id;mesh=next(x for x in groups[group]if x.id==name);face=selected['face'];bary=selected['bary'];ids=mesh.F[face];a=mesh.rest[ids];v=mesh.V[ids];pt0=bary@a;pt1=bary@v
    area0=np.linalg.norm(np.cross(a[1]-a[0],a[2]-a[0]));area1=np.linalg.norm(np.cross(v[1]-v[0],v[2]-v[0]));edges0=np.linalg.norm(a[[0,1,2]]-a[[1,2,0]],axis=1);edges1=np.linalg.norm(v[[0,1,2]]-v[[1,2,0]],axis=1)
    d=project(np.array([pt0,pt1]),pv,w,h)
    row.update({'muscle':name,'face':face,'ids':ids.tolist(),'bary':bary.tolist(),'weights':mesh.weights[ids].tolist(),'areaRatio':float(area1/max(area0,1e-30)),'edgeRatio':(edges1/np.maximum(edges0,1e-30)).tolist(),'sourceToPosedMm':float(np.linalg.norm(pt1-pt0)/.00555),'screenShift':(d[1,:2]-d[0,:2]).tolist(),'targetDepth':m['depth'] if m else None})
    if hitBone:
     boneMesh=hitBone['mesh'];row.update({'boneInFront':bool(m and hitBone['depth']<m['depth']-1e-8),'sourceSignedMm':boneMesh.signed(pt0,True),'posedSignedMm':boneMesh.signed(pt1,False)})
   rr.append(row);rows.append(row)
  valid=[z for z in rr if 'muscle' in z and z['bone'] is not None];validOcc=[z for z in valid if mode not in ('occluded','visibleHoleBone') or z.get('boneInFront')]
  signed=[z for z in validOcc if z.get('posedSignedMm',0)<-.1 and z.get('sourceSignedMm',0)>=-.1]
  by=collections.Counter((z['muscle'],z['bone'])for z in validOcc)
  rec={'group':group,'class':mode,'pixels':int(mm.sum()),'sampled':len(rr),'materialAndBoneInferred':len(valid),'orderConsistent':len(validOcc),'newInsideBoneOverPoint1':len(signed),'topPairs':[{'muscle':k[0],'bone':k[1],'n':n}for k,n in by.most_common(10)],'areaRatioMedian':float(np.median([z['areaRatio']for z in validOcc])) if validOcc else None,'shiftMmMedian':float(np.median([z['sourceToPosedMm']for z in validOcc])) if validOcc else None}
  summaries.append(rec);print('GAP_RAY',json.dumps(rec),flush=True)
(OUT/'rays.json').write_text(json.dumps({'scope':__doc__,'samples':rows,'summary':summaries,'releaseReady':False},indent=2))
