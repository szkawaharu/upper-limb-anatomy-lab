"""Actual 87-degree WebGL1 coverage attribution: exact prior stock and native
vertex/index arrays and 82 pinned bones, projected to the three actual camera
poses by a pixel-center CPU depth raster. Comparison with actual PNG masks;
unmodeled appendages/left muscles, shading, antialiasing and depth differences
remain explicit. Not medical or product acceptance."""
from pathlib import Path
import json,hashlib,re,numpy as np,ctypes as C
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
direct=patch('repaired-direct-1.5-30730.npz','3e804307910fa7b844671796189316cf39d0e27c9fb2af7622bbcf62754d193d');guarded=patch('combined-serr-self0730.npz','181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38')
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids={x['id']:x for x in atlas['verified']};bones={};boneRest={};entries={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));entries.update({x['id']:x['file']for x in man});assert len(entries)==82
# All raw STL triangles (duplicates do not alter pixel-center depth).
dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')])
for k,file in entries.items():
 b=(AT/file).read_bytes();assert H(b)==ids[file[:-4]]['sha256'];n=int(np.frombuffer(b,'<u4',count=1,offset=80)[0]);v=np.frombuffer(b,dt,count=n,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14)*S,1.70+(v[:,2]-1341)*S,(v[:,1]+72)*S+.08];F=np.arange(len(v),dtype=np.uint32).reshape(-1,3);boneRest[k]=(v.astype('<f4'),F)
 if k in rig:
  p=rig[k];v=Rotation.from_quat(p['q']).apply(v-np.array(p['rest']))+p['p']
 bones[k]=(v.astype('<f4'),F)
actual=Path('../../work0730/direct-actual');receipt=json.load(open(actual/'receipt.json'));assert receipt['complete'];names=list(stock)+list(bones);bn=np.arange(len(stock),len(names));latid=names.index('v59Lat');serrid=names.index('v58Serratus')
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
summary=[];witness={};rasterCache={}
for v0,view in enumerate(['oblique315','lateral','oblique']):
 i=4*v0;cam=receipt['frames'][i]['r']['camera'];w,h=cam['w'],cam['h'];out=empty(w,h)
 for k,(v,f) in (stock|bones).items():
  if k in base:continue
  render_mesh(out,v,f,k,cam)
 # Retain separate layers so changing one muscle has no unrelated raster change.
 layers={}
 for name,data in [('stock',stock),('base',base),('direct',direct),('guarded',guarded)]:
  layers[name]={}
  for k in base:
   z=empty(w,h);render_mesh(z,*data[k],k,cam);layers[name][k]=z
 modes={}
 for name,a,b in [('stock','stock','stock'),('lat-only','base','stock'),('serr-only','stock','base'),('native','base','base'),('direct','direct','direct'),('guarded','guarded','guarded')]:
  z=tuple(t.copy() for t in out);merge(z,layers[a]['v59Lat']);merge(z,layers[b]['v58Serratus']);modes[name]=z
 for kk in ['stock','native','guarded']:
  rasterCache[view+'-'+kk+'-depth']=modes[kk][0];rasterCache[view+'-'+kk+'-id']=modes[kk][1]
 rasterCache[view+'-bgdepth']=out[0];rasterCache[view+'-bgid']=out[1]
 im0=np.asarray(Image.open(actual/(view+'-stock-'+str(i)+'.png')).convert('RGB'));im1=np.asarray(Image.open(actual/(view+'-base-'+str(i+2)+'.png')).convert('RGB'));b0,r0=color_masks(im0);b1,r1=color_masks(im1)
 lb0=modes['stock'][1];lb1=modes['native'][1];m0=np.isin(lb0,bn);m1=np.isin(lb1,bn);actualnew=b1&~b0& r0;cpunew=m1&~m0&np.isin(lb0,[latid,serrid])
 both=actualnew&cpunew;interior=binary_erosion(b1,iterations=1)&binary_erosion(r0,iterations=1)&cpunew;target=both # preserve all witnesses, interior subset recorded
 out0={'view':view,'camera':cam,'stockCPUbone':int(m0.sum()),'stockActualBoneMask':int(b0.sum()),'nativeCPUbone':int(m1.sum()),'nativeActualBoneMask':int(b1.sum()),'stockBoneOverlap':int((m0&b0).sum()),'nativeBoneOverlap':int((m1&b1).sum()),'actualNewBoneStockRed':int(actualnew.sum()),'cpuNewBoneFromReplacedMuscles':int(cpunew.sum()),'confirmedBoth':int(both.sum()),'confirmedInterior':int(interior.sum()),'attribution':{},'modes':{}}
 for k in ['v59Lat','v58Serratus']:
  j=names.index(k);sel=target&(lb0==j)
  out0['attribution'][k]={'both':int(sel.sum()),'cpu':int((cpunew&(lb0==j)).sum()),'interior':int((interior&(lb0==j)).sum()),'bones':{names[u]:int((sel&(lb1==u)).sum())for u in np.unique(lb1[sel])}}
 for name,z0 in modes.items():out0['modes'][name]={'bonePixels':int(np.isin(z0[1],bn).sum()),'newCPUvsStock':int((np.isin(z0[1],bn)&~m0).sum())}
 summary.append(out0);print(json.dumps(out0,ensure_ascii=False),flush=True)
 ii,jj=np.nonzero(target); prior=lb0[target];new=lb1[target];ff=modes['stock'][2][target];bf=modes['native'][2][target];u=modes['stock'][3][target];vv=modes['stock'][4][target];bu=modes['native'][3][target];bv=modes['native'][4][target];pp=np.zeros((len(ii),3));rp=np.zeros_like(pp);bp=np.zeros_like(pp);brp=np.zeros_like(pp)
 for k in ['v59Lat','v58Serratus']:
  mask=prior==names.index(k);pp[mask]=points(stock[k],ff[mask],u[mask],vv[mask]);rp[mask]=points(rest[k],ff[mask],u[mask],vv[mask])
 for kk in np.unique(new):
  mask=new==kk;k=names[kk];bp[mask]=points(bones[k],bf[mask],bu[mask],bv[mask]);brp[mask]=points(boneRest[k],bf[mask],bu[mask],bv[mask])
 rasterCache[view+'-confirmed']=target;rasterCache[view+'-actualStockRed']=r0;rasterCache[view+'-actualNativeBone']=b1;rasterCache[view+'-pixelMask']=interior
 witness[view+'-pixel']=np.c_[ii,jj];witness[view+'-priorID']=prior;witness[view+'-boneID']=new;witness[view+'-priorFace']=ff;witness[view+'-boneFace']=bf;witness[view+'-stockPose']=pp;witness[view+'-stockRest']=rp;witness[view+'-bonePose']=bp;witness[view+'-boneRest']=brp;witness[view+'-interior']=interior[target]
 # Overlay confirmed source bone exposure on exact original screenshot.
 overlay=im1.copy();overlay[both& (lb0==latid)]=[255,180,0];overlay[both&(lb0==serrid)]=[0,235,230];Image.fromarray(overlay).save(D/(view+'-confirmed-overlay0800.png'))
(D/'visual-layer0800.json').write_text(json.dumps({'scope':__doc__,'rows':summary,'releaseReady':False},indent=2));np.savez_compressed(D/'visual-layer-witness0800.npz',names=np.asarray(names),**witness);np.savez_compressed(D/'raster-cache0800.npz',names=np.asarray(names),**rasterCache)
