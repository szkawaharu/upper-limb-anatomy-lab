"""Source-linked visible middle trapezius candidate CPU front-layer
comparison at the exact four recorded camera/rig views. Validate baseline
actual native ID bone pixels, predict visible change before native render.
Proxy only; not a real-screen/clinical/release conclusion."""
from pathlib import Path
import json,hashlib,ctypes as ct,sys,numpy as np
from PIL import Image,ImageDraw
from scipy.spatial.transform import Rotation
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();P=Path('/tmp/lab0600/h3-actual');Pay=Path('/tmp/lab0600/h3-payload');D=Path('../grid1400');G=Path('../grid0600');R=Path('/tmp/stock-broad0300');tag=sys.argv[1]
r=json.load(open(P/'receipt.json'));m=json.load(open(Pay/'manifest.json'));sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];assert rig==m['rig']['135']
def rd(p,t,h):b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
geom={}
for st in sr['source']:
 k=st['id'];q=next((x for x in m['rows']if x['kind']==k and x['mode']in ['raw135','pose-135']),None)
 if q:
  v=rd(Pay/q['hi'],'<f4',q['highSHA']).astype(float)+rd(Pay/q['lo'],'<f4',q['lowSHA']).astype(float);assert H(v.tobytes())==q['decodedSHA'];f=rd(Pay/q['f'],'<u4',q['facesSHA'])
 else:
  q=pose['files'][k];v=rd(R/q['name'],'<f4',q['sha']);q=st['files']['faces'];f=rd(R/'reference'/q['name'],'<u4',q['sha'])
 geom[k]=(v/S,f)
k='v59TrapMiddle';p=D/(tag+'-part');q=json.load(open(p/'receipt.json'));V=rd(p/'middle-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(p/'middle-faces.bin','<u4',q['facesSHA']);assert np.array_equal(F,geom[k][1])
bids={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'};atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in atlas['verified']}
for name,id in bids.items():
 b=(Path('/tmp/atlas0530')/(id+'.stl')).read_bytes();assert H(b)==idx[id]['sha256'];n=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);v=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];b0=rig[name];geom[name]=(Rotation.from_quat(b0['q']).apply(v-np.array(b0['rest'])/S)+np.array(b0['p'])/S,np.arange(len(v),dtype='<u4').reshape(-1,3))
names=list(geom);bi=[names.index(x)for x in bids];ki=names.index(k);lib=ct.CDLL('/tmp/fast-raster0600.so');fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def raster(V,F,c):
 yaw,p=c['yaw'],c['pitch'];z=np.array([np.sin(yaw)*np.cos(p),np.sin(p),np.cos(yaw)*np.cos(p)]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.asarray(c['target']);w,h=c['w'],c['h'];a=np.ascontiguousarray(np.c_[w/2+v@x*h/c['zoom'],h/2-v@y*h/c['zoom'],v@z],'<f8');F=np.ascontiguousarray(F,'<u4');d=np.empty((h,w),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(a.ctypes.data,F.ctypes.data,len(F),0,0,w,h,d.ctypes.data,i.ctypes.data,b.ctypes.data);return d
legend=list(r['legend']);palette=np.array([r['legend'][k]for k in legend],'u4');codes=(palette[:,0]<<16)|(palette[:,1]<<8)|palette[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(legend),dtype='i2');ix={k:i for i,k in enumerate(legend)}
frames={x['name']:x for x in r['frames']};rows=[]
for yaw in [45,90,315,0]:
 f0=frames[f'visible-{yaw}-base135-identifier'];c=f0['camera'];im=np.asarray(Image.open(P/(f0['name']+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==f0['capture']['sha'];p=im[:,:,:3].astype('u4');ID=lut[(p[:,:,0]<<16)|(p[:,:,1]<<8)|p[:,:,2]]
 Z=np.stack([raster(*geom[k],c)for k in names]);A=Z.argmax(0);valid=np.isfinite(Z.max(0));Z[ki]=raster(V,F,c);B=Z.argmax(0);valid1=np.isfinite(Z.max(0));q={}
 for b0 in bids:
  j=names.index(b0);m=ID==ix['bone:right:'+b0];a=(A==j)&valid;b=(B==j)&valid1
  q[b0]=dict(actual=int(m.sum()),matchedActual=int((m&a).sum()),proxyBefore=int(a.sum()),proxyAfter=int(b.sum()),removedActualMatched=int((m&a&~b).sum()),addedProxy=int((b&~a).sum()))
 rows.append(dict(yaw=yaw,bones=q,changedFront=int(((A!=B)&(valid|valid1)).sum())));print(rows[-1],flush=True)
guides=json.load(open(G/'middle-visible-guide0600.json'))['rows'];dist=[];move=[]
for q in guides:
 f=F[q['face']];b=np.array(q['bary']);current=np.array(q['current']);p=b@V[f];assert np.linalg.norm(b@geom[k][0][f]-current)<1e-8
 d=np.array(q['safeDelta']);delta=p-current;move.append(float(delta@d/max(np.linalg.norm(d),1e-15)));dist.append(float(np.linalg.norm(current-np.array(q['bonePosedMm']))-np.linalg.norm(p-np.array(q['bonePosedMm']))))
q=dict(scope=__doc__,tag=tag,rows=rows,guidePoints=len(guides),targetProgressMeanMm=float(np.mean(move)),guideImproved=int((np.asarray(move)>0).sum()),distanceReductionMeanMm=float(np.mean(dist)),releaseReady=False)
(G/(tag+'-visible-proxy0600.json')).write_text(json.dumps(q,indent=2));print(q,flush=True)
