"""CPU orthographic diagnostic of the exact visible shoulder ROI in original
WebGL1 four90 captures. Reproduce app's camera projection and rank source
triangles with depth; compare actual pixels. Only modeled 17 right muscles
and 3 right bones, not a replacement for original renderer or anatomy."""
from pathlib import Path
import hashlib,json,numpy as np,sys
from scipy.spatial.transform import Rotation
from PIL import Image,ImageDraw
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
H=lambda x:hashlib.sha256(x).hexdigest();S=.00555;R=Path('research');A=Path('/tmp/stock90-0330');D=Path('/tmp/four90-0330')
receipt=json.loads((A/'receipt.json').read_text());row=next(x for x in receipt['poses'] if x['fullPose']['elev']==90);cfg=json.load(open(D/'four90.json'));assert row['bones']==cfg['rig']
stock={}
for r in row['rows']:
 b=(A/r['positions']['file']).read_bytes();f=(A/r['faces']['file']).read_bytes();assert H(b)==r['positions']['sha'] and H(f)==r['faces']['sha'];stock[r['id']]=(np.frombuffer(b,'<f4').reshape(-1,3).astype(float),np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
native={};names={'mid':'v60DeltMid','post':'v60DeltPost','trap':'v59TrapUpper','lat':'v59Lat'}
for r in cfg['rows']:
 b=(D/r['v']).read_bytes();f=(D/r['f']).read_bytes();assert H(b)==r['vSHA'] and H(f)==r['fSHA'];native[names[r['kind']]]=(np.frombuffer(b,'<f4').reshape(-1,3).astype(float),np.frombuffer(f,'<u4').reshape(-1,3).astype(int))
# Same pinned original anatomical coordinate transform previously validated.
atlas=json.load(open('/tmp/atlas-receipt0330.json'));ids={x['id']:x for x in atlas['verified']};bones={}
for name,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 a=Path('/tmp/upper-limb-atlas',fn);assert H(a.read_bytes())==ids[a.stem]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(a));r.Update();po=r.GetOutput();xyz=vtk_to_numpy(po.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14)*S,1.70+(xyz[:,2]-1341)*S,(xyz[:,1]+72)*S+.08];q=cfg['rig'][name];v=Rotation.from_quat(q['q']).apply(v-q['rest'])+q['p'];f=vtk_to_numpy(po.GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int);bones[name]=(v,f)
actual=Path('../four90-original');rr=json.loads((actual/'receipt.json').read_text());fr=next(x['r']for x in rr['frames']if x['view']=='oblique315' and x['label']=='stock-ordinary');cam=fr['camera'];assert cam['w']==740 and cam['h']==620
yaw=cam['yaw'];pitch=cam['pitch'];target=np.array(cam['target']);z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);scale=cam['h']/cam['zoom']
x0,y0,x1,y1=320,155,450,235;w=x1-x0;h=y1-y0
idsName=list(stock)+list(bones);near=np.full((h,w),-np.inf)
def proj(v):
 v=v-target
 return np.c_[cam['w']/2+v@x*scale,cam['h']/2-v@y*scale,v@z]
def raster_mesh(V,F):
 v=proj(V);t=v[F];mn=t[:,:,:2].min(1);mx=t[:,:,:2].max(1)
 cf=np.flatnonzero((mn[:,0]<x1)&(mn[:,1]<y1)&(mx[:,0]>=x0)&(mx[:,1]>=y0));depth=np.full((h,w),-np.inf);face=np.full((h,w),-1,int);point=np.zeros((h,w,3));
 for i in cf:
  a=t[i];lo=np.maximum(np.floor(mn[i]).astype(int),[x0,y0]);hi=np.minimum(np.ceil(mx[i]).astype(int),[x1-1,y1-1]);dx,dy=np.meshgrid(np.arange(lo[0],hi[0]+1)+.5,np.arange(lo[1],hi[1]+1)+.5);uv=np.stack([dx-a[0,0],dy-a[0,1]],-1)
  e=a[1,:2]-a[0,:2];f=a[2,:2]-a[0,:2];den=e[0]*f[1]-e[1]*f[0]
  if abs(den)<1e-12:continue
  u=(uv[:,:,0]*f[1]-uv[:,:,1]*f[0])/den;v1=(e[0]*uv[:,:,1]-e[1]*uv[:,:,0])/den;b0=1-u-v1;zv=b0*a[0,2]+u*a[1,2]+v1*a[2,2]
  sl=(slice(lo[1]-y0,hi[1]-y0+1),slice(lo[0]-x0,hi[0]-x0+1));q=depth[sl];ok=(b0>=-1e-10)&(u>=-1e-10)&(v1>=-1e-10)&(zv>q)
  if ok.any():
   depth[sl][ok]=zv[ok];face[sl][ok]=i;pt=np.stack([b0,u,v1],-1);point[sl][ok]=(pt@V[F[i]])[ok]
 return depth,face,point
base={k:raster_mesh(v,f)for k,(v,f) in (stock|bones).items()};rep={k:raster_mesh(v,f)for k,(v,f) in native.items()}
modes={'stock':[],'trap':['v59TrapUpper'],'pair':['v60DeltMid','v60DeltPost'],'three':['v59TrapUpper','v60DeltMid','v60DeltPost'],'lat':['v59Lat'],'four':list(rep)}
out=[];layers={};color=np.array([[90,25,40],[50,50,50],[230,210,170],[125,200,125],[85,110,210]])
for name,changes in modes.items():
 zbuf=near.copy();lab=np.full((h,w),-1,int);face=np.full((h,w),-1,int);points=np.zeros((h,w,3))
 for j,k in enumerate(idsName):
  zz,ff,pp=(rep[k] if k in changes else base[k]);ok=zz>zbuf;zbuf[ok]=zz[ok];lab[ok]=j;face[ok]=ff[ok];points[ok]=pp[ok]
 layers[name]=(zbuf,lab,face,points)
 im=np.asarray(Image.open(actual/f'oblique315-{name}-ordinary.png').convert('RGB')).astype(float)[y0:y1,x0:x1]
 r,g,b=np.moveaxis(im,-1,0);mask=(r>=g)&(g>=b)&(g>70)&(g>r*.70)&(b>g*.60);bm=np.isin(lab,[idsName.index(k)for k in bones])
 out.append({'mode':name,'modeledBonePixels':int(bm.sum()),'actualBeigeMask':int(mask.sum()),'overlap':int((bm&mask).sum()),'precisionAgainstCoarseMask':float((bm&mask).sum()/max(bm.sum(),1)),'recallAgainstCoarseMask':float((bm&mask).sum()/max(mask.sum(),1)),'boneCounts':{k:int((lab==idsName.index(k)).sum())for k in bones}})
# Which original visible layer was lost at candidate-exposed pixel?
_,a,fa,pa=layers['stock'];_,b,fb,pb=layers['trap'];bm=np.isin(b,[idsName.index(k)for k in bones]);am=np.isin(a,[idsName.index(k)for k in bones]);new=bm&~am
provenance={idsName[i]:int((new&(a==i)).sum())for i in np.unique(a[new])if i>=0};boneSpread={k:int((new&(b==idsName.index(k))).sum()) for k in bones}
r={'scope':__doc__,'camera':cam,'roi':[x0,y0,x1,y1],'rows':out,'newVisibleBoneCPUPixelsTrapOnly':int(new.sum()),'previouslyVisibleLayer':provenance,'newBoneByID':boneSpread,'releaseReady':False};print(json.dumps(r,indent=2))
(Path('/tmp/four90-pair0330')/'shoulder-provenance0330.json').write_text(json.dumps(r,indent=2))
# Save mesh-specific witness coordinates for future controlled source-based repair.
np.savez_compressed('/tmp/four90-pair0330/shoulder-provenance0330.npz',pixel=np.argwhere(new),priorID=a[new],priorFace=fa[new],priorPoint=pa[new],newID=b[new],newFace=fb[new],newPoint=pb[new],names=np.array(idsName))
