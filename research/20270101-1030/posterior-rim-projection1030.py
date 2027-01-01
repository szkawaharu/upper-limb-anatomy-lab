"""Directional visual feasibility diagnostic for rejected direct source-frame taper.
Actual stock native ID + matched CPU front-triangle depth at measured135.
Potential visibility only, never actual renderer/clinical acceptance.
No failed candidate used as solver seed or allowed for release."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,ctypes as ct,importlib.util
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.ndimage import distance_transform_edt
P=Path('/tmp/stock-midpoint0030');C=Path('../grid1030/middle-ci');R=Path('research/20270101-1030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(P/'receipt.json'));assert sr==json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];rec=next(r for r in sr['source']if r['id']=='v60DeltPost')
def read(q,p,t,d=3):
 b=(p/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
X=read(rec['files']['rest'],P/'reference','<f4').astype('f8')/S;F=read(rec['files']['faces'],P/'reference','<u4');V=read(pose['files']['v60DeltPost'],P,'<f4').astype('f8')/S;w=read(rec['files']['weights'],P/'reference','<f4',1).ravel()
def tx(X,k):
 r=rig[k];return Rotation.from_quat(r['q']).apply(X-np.array(r['rest'])/S)+np.array(r['p'])/S
delta=tx(X,'scapula')-V;fixed=(w==0)|(w==1);delta[fixed]=0
wit=json.load(gzip.open(R/'deltoid-rim-witness1030.json.gz'));g=[x for x in wit if x['muscle']=='v60DeltPost'and x['bone']=='scapula'and abs(x['sourceSignedMm'])<=1 and x['actualSignedMm']>2 and x['actualSignedMm']-x['sourceSignedMm']>1 and not x['uncertain']];src=np.array([x['sourceMm']for x in g]);dist=cKDTree(src).query(X)[0]
def smooth(t):t=np.clip(t,0,1);return t*t*(3-2*t)
rows={r['tag']:r for r in json.load(open(R/'posterior-source-frame-screen1030.json'))['rows']}
Z={}
for taper in [.12,.2]:
 for rad in [8.,16.]:
  beta=(1-smooth(w/taper))*(1-smooth((dist-rad*.35)/(rad*.65)));beta[fixed]=0
  for gain in [.25,.5,1.]:
   tag=f't{taper:g}-r{rad:g}-g{gain:g}';Z[tag]=V+gain*beta[:,None]*delta;assert np.array_equal(Z[tag][fixed],V[fixed]);assert rows[tag]['newBadFaces'] or rows[tag]['oldBadWorsened']
lib=ct.CDLL(str(Path('../grid1030/fast-raster.so').resolve()));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def raster(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4');d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
atlas={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};bs={}
for k,id in [('scapula','FMA13395'),('humerus','FMA23130'),('clavicle','FMA13322')]:
 b=(Path('/tmp/atlas0530')/(id+'.stl')).read_bytes();assert H(b)==atlas[id]['sha256'];N=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=N)['v'].astype(float).reshape(-1,3);u,J=np.unique(v,axis=0,return_inverse=True);J=J.reshape(-1,3).astype('<u4');B=np.c_[-(u[:,0]+14),1.70/S+u[:,2]-1341,u[:,1]+72+.08/S];bs[k]=(B,tx(B,k),J)
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd);out=[]
for art in json.load(open(C/'artifacts.json')):
 p=C/art['group'];rep=json.load(open(p/'receipt.json'));assert rep['complete'];legend=rep['legend'];assert H((C/(art['group']+'.zip')).read_bytes())==art['sha256']
 for yaw in sorted({f['yaw']for f in rep['frames']}):
  f=next(x for x in rep['frames']if x['yaw']==yaw and x['mode']=='middle-original'and x['pass']=='identifier');c=f['camera'];assert f['bones']==rig;raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==f['capture']['sha'];im=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
  ma=np.all(im==np.array(legend['muscle:right:v60DeltPost']),axis=-1);fi,base,bc=raster(V,F,c);valid=np.isfinite(base);cand={k:raster(v,F,c)[1]for k,v in Z.items()}
  for bone,(BX,BP,BF)in bs.items():
   ba=np.all(im==np.array(legend['bone:right:'+bone]),axis=-1);bi,dep,bb=raster(BP,BF,c);visible=ba&(bi>=0)&np.isfinite(dep);baseOK=visible&((~valid)|(base<=dep+1e-8))
   y,x=np.where(baseOK);source=np.einsum('ij,ijk->ik',bb[y,x],BX[BF[bi[y,x]]]);near=np.zeros(baseOK.shape,bool)
   if len(source):
    with nd.Mesh(X,F)as M:d,_,_,fl,_=M.query(source,threads=3)
    near[y,x]=(abs(d)<=1)&(fl==0)
   # Existing posterior boundary near this bone, baseline projection consistent.
   dist0=distance_transform_edt(~ba);posterior=ma&(dist0<=5)&valid&np.isfinite(dep)&(base>dep-1e-8)
   for tag,z in cand.items():
    zvalid=np.isfinite(z);potential=baseOK&zvalid&(z>dep+1e-8);lost=posterior&((~zvalid)|(z<dep-1e-8));out.append(dict(yaw=yaw,bone=bone,tag=tag,nativeBonePixels=int(ba.sum()),matchedBaselineBone=int(baseOK.sum()),sourceNearMatched=int(near.sum()),predictedBoneOcclusion=int(potential.sum()),sourceNearPredictedOcclusion=int((potential&near).sum()),nativePosteriorBand=int(posterior.sum()),potentialBoneReveal=int(lost.sum()),rejectedShapeNewBadFaces=rows[tag]['newBadFaces'],rejectedShapeOldWorsened=rows[tag]['oldBadWorsened']))
q=dict(scope=__doc__,rows=out,releaseReady=False);(R/'posterior-rim-projection1030.json').write_text(json.dumps(q,indent=2))
for k in Z:
 r=[x for x in out if x['tag']==k and x['bone']=='scapula'];print(k,[(a['yaw'],a['predictedBoneOcclusion'],a['sourceNearPredictedOcclusion'],a['potentialBoneReveal'])for a in r])
