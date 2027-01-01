"""Independent CPU screen forecast using exact decoded prior and candidate
same material and actual native camera/stock/revealed-bone pixels. Compare
prior CPU forecast with actual native identifiers. Not actual new rendering
or anatomical bone coverage requirement."""
from pathlib import Path
import json,hashlib,gzip,ctypes as ct,sys,numpy as np
from scipy.ndimage import distance_transform_edt
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid1130');C=G/'native-ci';B=G/'prior-native-payload';tag=sys.argv[1];P=D/(tag+'-parts');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();new=json.load(open(P/'receipt.json'));old=json.load(open(B/'manifest.json'));assert new['allShapeAndOwnersPassed']
def r(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
lib=ct.CDLL(str((G/'fast-raster.so').resolve()));fn=lib.raster;p=ct.c_void_p;fn.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fn.restype=None
def raster(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4');d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fn(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return d
parts={}
for q in new['rows']:
 k=q['id'];a=next(x for x in old['rows']if x['mode']=='delt-clear135'and x['kind']==k);F=r(P/f'{k}-faces.bin','<u4',q['facesSHA']);assert a['facesSHA']==q['facesSHA'];oldV=r(B/a['hi'],'<f4',a['highSHA']).astype(float)+r(B/a['lo'],'<f4',a['lowSHA']).astype(float);assert H(oldV.tobytes())==a['decodedSHA'];V=r(P/f'{k}-decoded.bin','<f8',q['decodedSHA']);parts[k]=(oldV/S,V/S,F)
ix={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};bones={}
for k,f in [('scapula','FMA13395'),('humerus','FMA23130'),('clavicle','FMA13322')]:
 b=(Path('/tmp/atlas0530')/(f+'.stl')).read_bytes();assert H(b)==ix[f]['sha256'];N=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=N)['v'].astype(float).reshape(-1,3);u,F=np.unique(v,axis=0,return_inverse=True);F=F.reshape(-1,3).astype('<u4');X=np.c_[-(u[:,0]+14),1.70/S+u[:,2]-1341,u[:,1]+72+.08/S];bones[k]=(X,F)
rows=[]
for a in json.load(open(C/'artifacts.json')):
 g=str(a['group']);p=C/g;assert H((C/(g+'.zip')).read_bytes())==a['sha256'];rep=json.load(open(p/'receipt.json'));assert rep['complete'];leg=rep['legend'];yaw=int(g);f0=next(f for f in rep['frames']if f['mode']=='stock135'and f['pass']=='identifier');f1=next(f for f in rep['frames']if f['mode']=='clear135'and f['pass']=='identifier');assert f0['camera']==f1['camera']and f0['bones']==f1['bones'];c=f0['camera'];rig=f0['bones'];im=[]
 for f in [f0,f1]:
  b=(p/(f['name']+'.rgba')).read_bytes();assert H(b)==f['capture']['sha'];im.append(np.frombuffer(b,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3])
 col=np.array(list(leg.values()),'u4');lut=np.zeros(1<<24,'u1');lut[(col[:,0]<<16)|(col[:,1]<<8)|col[:,2]]=1;v=im[0].astype('u4');bg=lut[(v[:,:,0]<<16)|(v[:,:,1]<<8)|v[:,:,2]]==0;gap=distance_transform_edt(bg);outer=bg&(gap>3)
 dep0={};dep1={};mStock={};mOld={}
 for k,(A,V,F)in parts.items():
  dep0[k]=raster(A,F,c);dep1[k]=raster(V,F,c);co=np.array(leg['muscle:right:'+k]);mStock[k]=np.all(im[0]==co,axis=-1);mOld[k]=np.all(im[1]==co,axis=-1)
 def topmask(d,k):
  h=next(j for j in d if j!=k);return np.isfinite(d[k])&(~np.isfinite(d[h])|(d[k]>=d[h]))
 for k in parts:
  base=topmask(dep0,k)&outer;fresh=topmask(dep1,k)&outer;actual=mOld[k]&outer
  rows.append(dict(view=yaw,muscle=k,kind='outer',priorActual=int(actual.sum()),priorCPU=int(base.sum()),priorActualCPUMatch=int((actual&base).sum()),newForecast=int(fresh.sum()),priorActualMaxPx=float(gap[actual].max(initial=0)),priorCPUMaxPx=float(gap[base].max(initial=0)),newForecastMaxPx=float(gap[fresh].max(initial=0))))
 for bone,(X,F)in bones.items():
  r0=rig[bone];V=Rotation.from_quat(r0['q']).apply(X-np.array(r0['rest'])/S)+np.array(r0['p'])/S;d=raster(V,F,c);bm=np.all(im[1]==np.array(leg['bone:right:'+bone]),axis=-1);oldReveal=bm&(mStock['v60DeltMid']|mStock['v60DeltPost'])&np.isfinite(d);oldFront=np.maximum(np.where(np.isfinite(dep0['v60DeltMid']),dep0['v60DeltMid'],-np.inf),np.where(np.isfinite(dep0['v60DeltPost']),dep0['v60DeltPost'],-np.inf));newFront=np.maximum(np.where(np.isfinite(dep1['v60DeltMid']),dep1['v60DeltMid'],-np.inf),np.where(np.isfinite(dep1['v60DeltPost']),dep1['v60DeltPost'],-np.inf));base=oldReveal&(oldFront<=d+1e-8);coverage=base&(newFront>d+1e-8)
  rows.append(dict(view=yaw,bone=bone,kind='previousActualReveal',previousActualMatched=int(oldReveal.sum()),priorCPUMatched=int(base.sum()),newPotentialOcclusion=int(coverage.sum())))
out=dict(scope=__doc__,tag=tag,rows=rows,releaseReady=False);(G/(tag+'-contour-forecast.json')).write_text(json.dumps(out,indent=2));print(rows)
