"""Actual 87-degree WebGL1 coverage attribution: exact prior stock and native
vertex/index arrays and 82 pinned bones, projected to the three actual camera
poses by a pixel-center CPU depth raster. Comparison with actual PNG masks;
unmodeled appendages/left muscles, shading, antialiasing and depth differences
remain explicit. Not medical or product acceptance."""
from pathlib import Path
import json,hashlib,re,os,numpy as np,ctypes as C
from scipy.spatial.transform import Rotation
from PIL import Image,ImageDraw
from scipy.ndimage import binary_erosion
S=.00555;R=Path('research');D=Path('../../work0800/results');O=Path('../results');Q=Path('../../work0730/results');AT=Path('/tmp/atlas0530');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1)
lib=C.CDLL(str((D/'raster0800.so').resolve()));fn=lib.raster
fn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS'),C.c_int64,C.c_int,C.c_int,C.c_int,np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS')]
stock={};rest={};P=Path('/tmp/stock-native0700');r=json.load(open(P/'receipt.json'));assert r['allPassed'];pr=next(x for x in r['poses']if x['angle']==87);rig=pr['meta']['bones']
def read(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
for row in r['source']:
 k=row['id'];F=read(P/'reference',row['files']['faces'],'<u4');stock[k]=(read(P,pr['files'][k],'<f4'),F);rest[k]=(read(P/'reference',row['files']['rest'],'<f4'),F)
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def nr(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
lf=nr('faces').reshape(-1,3);lat=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');serr=q['positionsF32'];G=q['faces'];orig=np.r_[lat,serr];nlat=len(lat);base={'v59Lat':(lat,lf),'v58Serratus':(serr,G)};nrest={'v59Lat':(nr('sourceFloat32'),lf),'v58Serratus':(q['restF32'],G)}
def patch(file,sha):
 a=Q/file;assert H(a.read_bytes())==sha;z=np.load(a);v=orig.copy();v[z['index']]=z['position'];return {'v59Lat':(v[:nlat],lf),'v58Serratus':(v[nlat:],G)}
guarded=patch('combined-serr-self0730.npz','181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38');z=np.load(D/'localarap-risk-revert-40800.npz');vv=orig.copy();vv[z['index']]=z['position'];focus={'v59Lat':(vv[:nlat],lf),'v58Serratus':(vv[nlat:],G)};tr=np.load(Q/'trap87-corrected0730.npz');assert H(tr['position'].tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids={x['id']:x for x in atlas['verified']};bones={};boneRest={};entries={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));entries.update({x['id']:x['file']for x in man});assert len(entries)==82
# All raw STL triangles (duplicates do not alter pixel-center depth).
dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')])
for k,file in entries.items():
 b=(AT/file).read_bytes();assert H(b)==ids[file[:-4]]['sha256'];n=int(np.frombuffer(b,'<u4',count=1,offset=80)[0]);v=np.frombuffer(b,dt,count=n,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14)*S,1.70+(v[:,2]-1341)*S,(v[:,1]+72)*S+.08];F=np.arange(len(v),dtype=np.uint32).reshape(-1,3);boneRest[k]=(v.astype('<f4'),F)
 if k in rig:
  p=rig[k];v=Rotation.from_quat(p['q']).apply(v-np.array(p['rest']))+p['p']
 bones[k]=(v.astype('<f4'),F)
actual=Path('../../work0900/focus-actual');archive=Path('../../work0900/results');maskManifest=None
if (actual/'receipt.json').exists() and os.environ.get('MASK_ONLY','0')!='1':receipt=json.load(open(actual/'receipt.json'));assert receipt['complete']
else:
 maskManifest=json.load(open(archive/'material-visual-masks0900.json'));mp=archive/'material-visual-masks0900.npz';assert H(mp.read_bytes())==maskManifest['maskSHA'];mpack=np.load(mp)
names=list(stock)+list(bones);bn=np.arange(len(stock),len(names));latid=names.index('v59Lat');serrid=names.index('v58Serratus')
def cam_params(cam):
 yaw=cam['yaw'];pitch=cam['pitch'];tar=np.array(cam['target']);z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=N(x);y=np.cross(z,x);return tar,x,y,z,cam['h']/cam['zoom']
def empty(w,h):return (np.full((h,w),-np.inf),np.full((h,w),-1,np.int32),np.full((h,w),-1,np.int32),np.zeros((h,w),np.float32),np.zeros((h,w),np.float32))
def render_mesh(out,V,F,k,cam):
 tar,x,y,z,scale=cam_params(cam);v=V.astype(float)-tar
 t=np.ascontiguousarray(np.c_[cam['w']/2+v@x*scale,cam['h']/2-v@y*scale,v@z]);fn(t,np.ascontiguousarray(F,dtype=np.uint32),len(F),cam['w'],cam['h'],names.index(k),*out)
def merge(out,other):
 mask=other[0]>out[0]
 for a,b in zip(out,other):a[mask]=b[mask]
def color_masks(a):
 a=a.astype(float);r,g,b=np.moveaxis(a[:,:,:3],-1,0);bone=(r>115)&(g>100)&(b>75)&(r>g)&(g>b)&((r-g)<60)&((g-b)<60)&(r/np.maximum(b,1)<1.8);red=(r>g*1.3)&(r>b*1.2)&(r>50)
 return bone,red
def points(vf,face,u,v):
 V,F=vf;tri=V[F[face]];return (1-u-v)[:,None]*tri[:,0]+u[:,None]*tri[:,1]+v[:,None]*tri[:,2]
# The prior exact source-confirmed pixel IDs are immutable evidence.
# Use the same camera with corrected upper trap and current actual focus mesh.
OUT=Path('../../work0900/results');witness=np.load(D/'visual-layer-witness0800.npz');cache={};summary=[]
assert np.array_equal(witness['names'],np.asarray(names)),(witness['names'][:20],names[:20])
for v0,view in enumerate(['oblique315','lateral','oblique']):
 i=4*v0;cam=receipt['frames'][i]['r']['camera'] if maskManifest is None else maskManifest['cameraRows'][v0]['camera'];w,h=cam['w'],cam['h'];out=empty(w,h);st=empty(w,h)
 for k,(v,f) in (stock|bones).items():
  render_mesh(st,v,f,k,cam)
  if k in base:continue
  if k=='v59TrapUpper':render_mesh(out,tr['position'],tr['faces'],k,cam)
  else:render_mesh(out,v,f,k,cam)
 bg=tuple(t.copy()for t in out);cache[view+'-bgdepth']=bg[0];cache[view+'-bgid']=bg[1]
 for k,(v,f) in focus.items():render_mesh(out,v,f,k,cam)
 if maskManifest is None:
  stockP=np.asarray(Image.open(actual/(view+'-stock-'+str(i)+'.png')).convert('RGBA'));baseP=np.asarray(Image.open(actual/(view+'-candidate-'+str(i+1)+'.png')).convert('RGBA'));assert H(stockP[::-1].tobytes())==receipt['frames'][i]['r']['capture']['sha'];assert H(baseP[::-1].tobytes())==receipt['frames'][i+1]['r']['capture']['sha'];boneP,redP=color_masks(stockP);boneB,redB=color_masks(baseP)
 else:
  redP=mpack[view+'-actualStockRed'];boneB=np.zeros((h,w),bool)
 mm=np.zeros((h,w),bool);pix=witness[view+'-pixel'];mm[tuple(pix.T)]=True
 cache[view+'-confirmed']=mm;cache[view+'-actualStockRed']=redP;cache[view+'-baseid']=out[1];cache[view+'-basedepth']=out[0];cache[view+'-stockid']=st[1]
 row={'view':view,'camera':cam,'confirmed':int(mm.sum()),'baselineCPUbone':int(np.isin(out[1],bn).sum()),'coarseActualBone':int(boneB.sum()) if maskManifest is None else maskManifest['cameraRows'][v0]['coarseActualBone'],'confirmedStillBoneCPU':int((mm&np.isin(out[1],bn)).sum())};print(row,flush=True);summary.append(row)
np.savez_compressed(OUT/os.environ.get('MASK_OUTPUT','raster-cache0900.npz'),names=np.asarray(names),**cache);(OUT/os.environ.get('MASK_SUMMARY','raster-restore0900.json')).write_text(json.dumps({'scope':'Exact original source and current e11253 plus corrected trap CPU projection; actual camera and original witness arrays verified; not physical rendering', 'rows':summary,'releaseReady':False},indent=2))
