"""Geometric scapula/lat overlap in calibrated scapular-plane projection.
Literature motivates dynamic sliding overlap; our source and poses are not
the study participants or CT method/arm-up ROM. This diagnostic cannot
verify true attachment, clinical overlap, or appropriate trajectory."""
from pathlib import Path
import numpy as np,json,re,hashlib,ctypes as C
from scipy.spatial.transform import Rotation
from PIL import Image
R=Path('research');OUT=Path('../../work1000/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1)
m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype('<u4');L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);n=len(L)
q=np.load('../results/serratus-native-repaired-870700.npz');orig=np.r_[L,q['positionsF32']]
# Actual source scapula triangle mesh.
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));row=next(x for x in atlas['verified']if x['id']=='FMA13395');b=Path('/tmp/atlas0530/FMA13395.stl').read_bytes();assert H(b)==row['sha256'];dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);vb=np.frombuffer(b,dt,count=int(np.frombuffer(b,'<u4',count=1,offset=80)[0]),offset=84)['v'].reshape(-1,3).astype(float);vb=np.c_[-(vb[:,0]+14),1.70/S+vb[:,2]-1341,vb[:,1]+72+.08/S];Fbone=np.arange(len(vb),dtype=np.uint32).reshape(-1,3)
def atlasToWorldMM(x):a,b,c=x;return np.array([-(a+14),1.70/S+c-1341,b+72+.08/S])
txt=Path('anatomy/shoulder-rig-data.js').read_text()
pts={k:atlasToWorldMM(json.loads(re.search(k+r':(\[[^\]]+\])',txt).group(1).replace(',.',',0.').replace('[-.','[-0.')))for k in ['AA','TS','AI']}
x=pts['AA']-pts['TS'];x/=N(x);y=pts['AI']-pts['TS'];y-=x*(x@y);y/=N(y);z=np.cross(x,y);z*=1 if z[2]>0 else -1;frame=np.stack([x,y,z],1);assert np.max(abs(frame.T@frame-np.eye(3)))<1e-10
P0=Path('/tmp/stock-native0700');stock=json.load(open(P0/'receipt.json'));sr=next(r for r in stock['source']if r['id']=='v59Lat')
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
SF=get(P0/'reference',sr['files']['faces'],'<u4');SX=get(P0/'reference',sr['files']['rest'],'<f4').astype(float)/S
rig=json.load(open(R/'20261230-0630/rig-native85-87.json'))
I={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def local(v,a):
 r=I if a==0 else rig[f'{a:g}']['scapula'];return (Rotation.from_quat(r['q']).inv().apply(v-np.asarray(r['p'])/S)+np.asarray(r['rest'])/S-pts['TS'])@frame
# All rasterize into same anatomical plane and resolution; positive
# superficial comparison uses actual posterior-normal direction.
vbone=(vb-pts['TS'])@frame;lo=np.floor(vbone[:,:2].min(0))-1;hi=np.ceil(vbone[:,:2].max(0))+1
lib=C.CDLL(str(Path('../../work0800/results/raster0800.so').resolve()));fn=lib.raster;fn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS'),C.c_int64,C.c_int,C.c_int,C.c_int,np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS')]
def rast(v,f,step):
 wh=np.ceil((hi-lo)/step).astype(int);w,h=wh;d=np.full((h,w),-np.inf);i=np.full((h,w),-1,np.int32);face=i.copy();u=np.zeros((h,w),np.float32);uv=u.copy();p=np.ascontiguousarray(np.c_[(v[:,:2]-lo)/step,v[:,2]]);fn(p,np.ascontiguousarray(f,dtype=np.uint32),len(f),int(w),int(h),0,d,i,face,u,uv);return d
data=[('neutral-native-source',0,X,F),('neutral-stock-source',0,SX,SF)]
mp=json.load(open(Path('../../work0930/results/guard-temporal-area-full0930.json')))['rows']
for ang in [86,86.5,87]:
 v=np.fromfile(Path('../../work0930/results/temporal-area-knots')/f'candidate-{ang:g}.f32','<f4').reshape(-1,3);assert H(v.tobytes())==next(x['candidateSHA']for x in mp if x['angle']==ang);data.append(('guarded-native',ang,v[:n].astype(float)/S,F))
 b=np.fromfile(Path('../../work0930/results/temporal-area-knots')/f'base-{ang:g}.f32','<f4').reshape(-1,3);data.append(('prior-native',ang,b[:n].astype(float)/S,F))
for ang in [86,87]:
 p=next(x for x in stock['poses']if x['angle']==ang);data.append(('stock',ang,get(P0,p['files']['v59Lat'],'<f4').astype(float)/S,SF))
for name,p in [('local-ambient',OUT/'shared-curl-local-four-6-21000.npz'),('large-failed-ambient',OUT/'shared-curl-grid-four-6-101000.npz'),('sliding-first-failed',OUT/'sliding-combined-first1000.npz')]:
 q=np.load(p);v=orig.copy();v[q['index']]=q['position'];data.append((name,87,v[:n].astype(float)/S,F))
rows=[];imgs=[]
for step in [1.,.5,.25]:
 db=rast(vbone,Fbone,step);mask=np.isfinite(db);den=int(mask.sum())
 for name,ang,v,f in data:
  dl=rast(local(v,ang),f,step);inside=mask&np.isfinite(dl);posterior=inside&(dl>db+.0001);anterior=inside&(dl<db-.0001);near=inside&~posterior&~anterior;row={'model':name,'angle':ang,'pixelMm':step,'scapulaAreaMm2':float(den)*step**2,'overlapPercent':float(100*inside.sum()/den),'posteriorOverlapPercent':float(100*posterior.sum()/den),'anteriorOverlapPercent':float(100*anterior.sum()/den),'nearPercent':float(100*near.sum()/den)};rows.append(row)
  if step==.5:
   im=np.zeros((*mask.shape,3),np.uint8);im[mask]=[189,166,118];im[inside]=[141,39,48];im[anterior]=[57,129,180];imgs.append(Image.fromarray(np.flipud(im)))
  print(row,flush=True)
# visual reference images: yellow=bone, red=projected posterior lat,
# blue=projected overlap but lat behind posterior bone surface.
W,H0=imgs[0].size;im=Image.new('RGB',(W*4,H0*((len(imgs)+3)//4)),(38,38,38))
for j,x in enumerate(imgs):im.paste(x,(j%4*W,j//4*H0))
im.save(OUT/'scapular-overlap-sliding1000.png')
(OUT/'scapular-overlap-sliding1000.json').write_text(json.dumps({'scope':__doc__,'method':'Calibrated scapular-plane projection; not CT patient population or medical validation. Red posterior projected overlap; no inference about attachment.','rows':rows,'releaseReady':False},indent=2))
