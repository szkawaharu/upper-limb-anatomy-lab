"""Localize the single actual coarse RGB threshold change of safe material
candidate. CPU front bone is unchanged, so identify nearby moving source
triangles and potential edge coverage change; no claim of true new exposure."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../../work0800/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];b=orig.copy();q=np.load(D/'localarap-risk-revert-40800.npz');b[q['index']]=q['position'];p=OUT/'material-safe-combined2-0900.npz';assert H(p.read_bytes())=='fbc87adedb0a19c16bc6e192b8b5227191ec05e22e276cc109efe80127f2fb8e';q=np.load(p);v=orig.copy();v[q['index']]=q['position'];ff=np.r_[F,G+nlat];change=(b[ff]!=v[ff]).any((1,2));ids=np.flatnonzero(change);cam=next(x['camera']for x in json.load(open(OUT/'raster-restore0900.json'))['rows']if x['view']=='oblique');tar=np.array(cam['target']);yaw=cam['yaw'];pitch=cam['pitch'];z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=N(x);y=np.cross(z,x);sc=cam['h']/cam['zoom'];a=np.array([302.5,411.5]);ca=np.load(OUT/'raster-cache0900.npz');depth=float(ca['oblique-basedepth'][411,302]);print('prior front depth',depth)
def proj(v):
 V=v.astype(float)-tar;return np.c_[cam['w']/2+V@x*sc,cam['h']/2-V@y*sc,V@z]
P0=proj(b);P1=proj(v);T0=P0[ff[ids]];T1=P1[ff[ids]];lo=np.minimum(T0.min(1),T1.min(1));hi=np.maximum(T0.max(1),T1.max(1));rows=[];risk={}
for rad in [.5,1.,2.,4.]:
 sel=((lo[:,:2]<=a+rad)&(hi[:,:2]>=a-rad)).all(1)&(hi[:,2]>=depth-.00555*2.);i=ids[sel];ii=np.unique(ff[i]);ii=ii[(b[ii]!=v[ii]).any(1)];rows.append({'radiusPx':rad,'affectedFaces':len(i),'latFaces':int((i<len(F)).sum()),'serrFaces':int((i>=len(F)).sum()),'changedVertices':len(ii),'maxSourceMoveMm':float(N((v[ii].astype(float)-b[ii])/S).max(initial=0)),'faceIDs':i.tolist()});risk[str(rad)]=ii
print(rows);np.savez_compressed(OUT/'safe-material-pixel-risk0900.npz',**risk);(OUT/'safe-material-pixel-risk0900.json').write_text(json.dumps({'scope':__doc__,'pixel':[411,302],'priorCPUfront':'R7','actual coarse pixel baseRGB':[121,94,82],'candidateRGB':[125,111,94],'rows':rows,'releaseReady':False},indent=2))
