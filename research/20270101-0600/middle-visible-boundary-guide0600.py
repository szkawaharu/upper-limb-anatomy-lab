"""Use actually visible middle-trapezius silhouette adjacent to source
clavicle-gap pixels. Map via CPU raster to original exact material
child triangle; prefer view-facing points, preserve authored bone-distance
reserve and true attachment support. Motion guide, no forced bone cover."""
from pathlib import Path
import json,gzip,hashlib,ctypes as ct,sys,numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt
from scipy.spatial.transform import Rotation
import importlib.util
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();P=Path('/tmp/lab0600/h3-actual');Pay=Path('/tmp/lab0600/h3-payload');Gap=Path('/tmp/lab0600/source-gap');D=Path('../grid1400');G=Path('../grid0100');Out=Path('../grid0600');Out.mkdir(exist_ok=True)
r=json.load(open(P/'receipt.json'));m=json.load(open(Pay/'manifest.json'));z=np.load('research/20270101-0130/middle-shoulder-gap-b0130.npz')
raw=json.load(open('research/20270101-0130/middle-shoulder-gap-b0130-hybrid-part-receipt.json'))
part=G/'middle-trap-localh2-base0100-source1630';a=np.load(part/'source.npz');X=a['sourceMm'];F=a['faces'];PA=a['parents'];assert H(X.tobytes())==raw['sourceMmSHA']and H(F.tobytes())==raw['facesSHA']and H(PA.tobytes())==raw['parentSHA']
q=next(q for q in m['rows']if q['kind']=='v59TrapMiddle'and q['mode']=='raw135')
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
Y=(rd(Pay/q['hi'],'<f4',q['highSHA']).astype(float)+rd(Pay/q['lo'],'<f4',q['lowSHA']).astype(float))/S
assert H((rd(Pay/q['hi'],'<f4',q['highSHA']).astype(float)+rd(Pay/q['lo'],'<f4',q['lowSHA']).astype(float)).tobytes())==raw['decodedSHA'];assert np.array_equal(F,rd(Pay/q['f'],'<u4',q['facesSHA']))
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
witness=json.load(gzip.open(Gap/'source-relative-gap-witness0600.json.gz'));witness=[q for q in witness if q['bone']=='clavicle'and q['sourceNearestMuscle']=='v59TrapMiddle']
assert len(witness)==379
names=list(r['legend']);palette=np.array([r['legend'][k]for k in names],'u4');code=(palette[:,0]<<16)|(palette[:,1]<<8)|palette[:,2];lut=np.full(1<<24,-1,'i2');lut[code]=np.arange(len(names),dtype='i2');idx=names.index('muscle:right:v59TrapMiddle');frames={q['name']:q for q in r['frames']}
lib=ct.CDLL('/tmp/fast-raster0600.so');fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def basis(c):
 y,p=c['yaw'],c['pitch'];v=np.array([np.sin(y)*np.cos(p),np.sin(p),np.cos(y)*np.cos(p)]);v/=np.linalg.norm(v);x=np.cross([0,1,0],v);x/=np.linalg.norm(x);return x,np.cross(v,x),v
def raster(c):
 x,y,v=basis(c);W=Y*S-np.asarray(c['target']);w,h=c['w'],c['h'];t=np.ascontiguousarray(np.c_[w/2+W@x*h/c['zoom'],h/2-W@y*h/c['zoom'],W@v],dtype='<f8');d=np.empty((h,w),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(t.ctypes.data,F.ctypes.data,len(F),0,0,w,h,d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
# Exact original source clavicle, signed distance for source proximity.
b=Path('/tmp/atlas0530/FMA13322.stl').read_bytes();n=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);v,Fb=np.unique(v,axis=0,return_inverse=True);Fb=Fb.reshape(-1,3).astype('<u4');V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S]
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
rows=[];stats=[]
for yaw in [45,315,0]:
 name=f'visible-{yaw}-base135-identifier';f=frames[name];im=np.asarray(Image.open(P/(name+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];v=im[:,:,:3].astype('u4');ID=lut[(v[:,:,0]<<16)|(v[:,:,1]<<8)|v[:,:,2]];dist,near=distance_transform_edt(ID!=idx,return_indices=True)
 c=f['camera'];x,y,view=basis(c);face,depth,bary=raster(c);rows0=[];counts=dict(witness=0,near=0,front=0,free=0,sourceNear=0)
 for w in witness:
  if w['yaw']!=yaw:continue
  counts['witness']+=1;gx,gy=w['pixel']
  if dist[gy,gx]>18 or dist[gy,gx]<1:continue
  py,px=near[:,gy,gx];fi=int(face[py,px]);b=bary[py,px]
  if fi<0 or not np.isfinite(depth[py,px]):continue
  counts['near']+=1;cur=b@Y[F[fi]];src=b@X[F[fi]];bone=np.array(w['bonePosedMm'])
  # The resampled visible muscle edge must already be on the viewer-facing
  # side of this exposed bone point; a behind-bone motion cannot show.
  dz=(cur-bone)@view
  if dz<.12:continue
  counts['front']+=1
  if np.any(src<z['lo'])or np.any(src>z['lo']+4*(z['n']-1)):continue
  j,bw=weights(src[None,:],z['lo'],z['n'],4.);freeWeight=float((bw*~np.isin(j,z['pinScapula'])).sum())
  if freeWeight<.15:continue
  counts['free']+=1
  shift=(gx-px)*x-(gy-py)*y;shift*=c['zoom']/c['h']/S;L=np.linalg.norm(shift)
  # Stop before exposed target pixel: enough to advance edge but not force overlap.
  shift*=min(.8,max(0,L-.2))/max(L,1e-10)
  rows0.append(dict(yaw=yaw,source=src.tolist(),current=cur.tolist(),boneSourceMm=w['boneSourceMm'],bonePosedMm=bone.tolist(),sourceGapMm=w['sourceSeparationIncreaseMm'],sourceBoneDistance=w['sourceDistanceMm'],posedBoneDistance=w['sameSourceMusclePoseDistanceMm'],visiblePixel=[int(px),int(py)],targetPixel=[gx,gy],sourceParent=int(PA[fi]),face=fi,bary=b.tolist(),viewDepthLeadMm=float(dz),freeWeight=freeWeight,safeDelta=shift.tolist()))
 if rows0:
  with nd.Mesh(V,Fb)as M:d,_,_,fl,_=M.query(np.array([x['source']for x in rows0]),threads=4)
  for q,s0,f0 in zip(rows0,d,fl):
   if abs(s0)>3.5 or (f0!=0 and abs(s0)>1e-6):continue
   counts['sourceNear']+=1;q['visibleSourceToClavicleMm']=float(s0);q['weight']=float(min(q['sourceGapMm'],5)*q['freeWeight']);rows.append(q)
 stats.append(dict(yaw=yaw,**counts))
# Deduplicate in actual source coordinate cells; preserve directions from the
# strongest independent view. Different guides at same point are not counted twice.
out=[];seen=set()
for q in sorted(rows,key=lambda q:-q['weight']):
 k=tuple(np.floor(np.array(q['source'])/.75).astype(int))
 if k in seen:continue
 seen.add(k);out.append(q)
rec=dict(scope=__doc__,candidate='middle-shoulder-gap-b0130',rows=out,counts=stats,guideCount=len(out),releaseReady=False)
(Out/'middle-visible-guide0600.json').write_text(json.dumps(rec,indent=2));print(stats,'unique',len(out),flush=True)
