"""CPU same camera raster diagnostic of source-material candidate; exact prior
actual confirmed source-exposed pixels, current baseline e11253, corrected
trap and 82 bone/15 other stock surfaces. Not real WebKit or anatomy truth."""
from pathlib import Path
import numpy as np,json,hashlib,sys,ctypes as C
D=Path('../../work0800/results');O=Path('../../work0900/results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda x:hashlib.sha256(x).hexdigest();P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
F=rd('faces').astype(np.uint32);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');G=q['faces'].astype(np.uint32);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];base=orig.copy();z=np.load(D/'localarap-risk-revert-40800.npz');base[z['index']]=z['position'];ca=np.load(O/'raster-cache0900.npz');names=list(ca['names']);bones=np.arange(17,len(names));cams=json.load(open(O/'raster-restore0900.json'))['rows'];lib=C.CDLL(str((D/'raster0800.so').resolve()));fn=lib.raster;fn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.uint32,flags='C_CONTIGUOUS'),C.c_int64,C.c_int,C.c_int,C.c_int,np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float32,flags='C_CONTIGUOUS')]
def cam_params(cam):
 yaw=cam['yaw'];pitch=cam['pitch'];tar=np.array(cam['target']);z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=N(x);y=np.cross(z,x);return tar,x,y,z,cam['h']/cam['zoom']
rows=[]
for f0 in sys.argv[1:]:
 path=O/f0;p=np.load(path);v=orig.copy();v[p['index']]=p['position'];rr=[]
 for c in cams:
  view=c['view'];cam=c['camera'];w,h=cam['w'],cam['h'];depth=ca[view+'-bgdepth'].copy();lab=ca[view+'-bgid'].copy();face=np.full((h,w),-1,np.int32);bu=np.zeros((h,w),np.float32);bv=bu.copy();tar,x,y,z,sc=cam_params(cam)
  for k,V,T in [('v59Lat',v[:nlat],F),('v58Serratus',v[nlat:],G)]:
   V=V.astype(float)-tar;t=np.ascontiguousarray(np.c_[w/2+V@x*sc,h/2-V@y*sc,V@z]);fn(t,T,len(T),w,h,names.index(k),depth,lab,face,bu,bv)
  old=np.isin(ca[view+'-baseid'],bones);now=np.isin(lab,bones);target=ca[view+'-confirmed'];rr.append({'view':view,'additionalConfirmedRecovered':int((target&old&~now&(lab>=0)).sum()),'additionalBonePixels':int((now&~old).sum()),'additionalBoneWhereStockActualRed':int((now&~old&ca[view+'-actualStockRed']).sum()),'allRecovered':int((old&~now&(lab>=0)).sum()),'confirmedTotalStillRecovered':int((target&~now&(lab>=0)).sum())})
 row={'file':f0,'sha':H(path.read_bytes()),'visual':rr};rows.append(row);print(json.dumps(row),flush=True)
(O/'material-visual0900.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
