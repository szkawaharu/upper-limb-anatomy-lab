"""Current high-135 actual identifier pass paired with exact atlas source.
Project actual rigid shoulder bones at the recorded camera, validate CPU
front layer against native WebKit IDs; trace source-near/posed-separated
bone points and same-source nearest muscle. Open stock mesh distances
are unsigned, no clinical coverage or attachment inference."""
from pathlib import Path
import json,hashlib,ctypes as ct,subprocess,gzip,sys,importlib.util
from collections import Counter
from scipy.spatial.transform import Rotation
import numpy as np
from PIL import Image,ImageDraw
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();P=Path(sys.argv[1]);O=Path(sys.argv[2]);W=Path(sys.argv[3]);W.mkdir(exist_ok=True,parents=True)
r=json.load(open(P/'receipt.json'));m=json.load(open(O/'manifest.json'));sr=json.load(open('/tmp/stock-broad0300/receipt.json'));assert r['complete'] and sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];assert rig==m['rig']['135']
ss=Path('/tmp/source0600');raw=json.load(open(ss/'receipt.json'));stock=Path('/tmp/stock-broad0300');source={};actual={};closed={}
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
for st in sr['source']:
 k=st['id'];q=next(x for x in raw['rows']if x['id']==k);F=rd(ss/(k+'-faces.u32'),'<u4',q['facesSHA'])
 if q['source']=='exact atlas':
  v=rd(ss/(k+'-raw.f64'),'<f8',q['vertexSHA']);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S]
 else:V=rd(ss/(k+'-coarse.f32'),'<f4',q['vertexSHA']).astype(float)/S
 source[k]=(V,F,q['closed'])
 row=next((x for x in m['rows']if x['kind']==k and x['mode']in ['raw135','pose-135']),None)
 if row:
  hi=rd(O/row['hi'],'<f4',row['highSHA']);lo=rd(O/row['lo'],'<f4',row['lowSHA']);v=hi.astype(float)+lo.astype(float);assert H(v.tobytes())==row['decodedSHA'];F=rd(O/row['f'],'<u4',row['facesSHA']);actual[k]=(v/S,F,True)
 else:
  v=pose['files'][k];F=st['files']['faces'];actual[k]=(rd(stock/v['name'],'<f4',v['sha']).astype(float)/S,rd(stock/'reference'/F['name'],'<u4',F['sha']),False)
keys=list(source);assert len(keys)==17
boneIds={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'};atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in atlas['verified']}
bones={}
for k,id in boneIds.items():
 b=(Path('/tmp/atlas0530')/(id+'.stl')).read_bytes();assert H(b)==idx[id]['sha256'];n=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(b,dtype=dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=np.arange(len(V),dtype='<u4').reshape(-1,3);b0=rig[k];Z=Rotation.from_quat(b0['q']).apply(V-np.array(b0['rest'])/S)+np.array(b0['p'])/S;bones[k]=(V,Z,F)
so=Path('/tmp/fast-raster0600.so');subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC','-o',str(so),'research/20261231-1730/fast-raster1730.cpp'],check=True);lib=ct.CDLL(str(so));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def project(V,c):
 y,p=c['yaw'],c['pitch'];z=np.array([np.sin(y)*np.cos(p),np.sin(p),np.cos(y)*np.cos(p)]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V*S-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z]
def raster(V,F,c):
 v=np.ascontiguousarray(project(V,c),dtype='<f8');f=np.ascontiguousarray(F,dtype='<u4');w,h=c['w'],c['h'];d=np.empty((h,w),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),0,0,w,h,d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
names=list(r['legend']);palette=np.array([r['legend'][k]for k in names],'u4');code=(palette[:,0]<<16)|(palette[:,1]<<8)|palette[:,2];lut=np.full(1<<24,-1,'i2');lut[code]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)}
frames={x['name']:x for x in r['frames']};rows=[];witness=[];mont=Image.new('RGB',(740,4*330),'white');dr=ImageDraw.Draw(mont)
for vi,yaw in enumerate([45,90,315,0]):
 name=f'visible-{yaw}-base135-identifier';f=frames[name];assert f['bones']==rig and f['fullPose']['elev']==135
 im=np.asarray(Image.open(P/(name+'.png')).convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];a=im[:,:,:3].astype('u4');ID=lut[(a[:,:,0]<<16)|(a[:,:,1]<<8)|a[:,:,2]]
 normal=np.asarray(Image.open(P/(f'visible-{yaw}-base135-normal.png')).convert('RGBA'));assert H(normal[::-1].tobytes())==frames[f'visible-{yaw}-base135-normal']['capture']['sha']
 c=f['camera'];bn=list(bones);br=[raster(Z,F,c)for V,Z,F in bones.values()];depth=np.stack([q[1]for q in br]);front=depth.argmax(0);best=depth.max(0)
 for j,k in enumerate(keys):
  q=raster(*actual[k][:2],c);z=q[1];take=z>best;front[take]=j+3;best[take]=z[take]
 rec=dict(yaw=yaw,components=[]);heat=normal[:,:,:3].copy()
 for j,k in enumerate(bn):
  mask=ID==ix['bone:right:'+k];matched=mask&(front==j)&np.isfinite(best);yy,xx=np.where(matched)
  # One sample per 2x2 pixel block, deterministic nearest to block origin.
  cells=np.c_[yy//2,xx//2];_,take=np.unique(cells,axis=0,return_index=True);yy=yy[take];xx=xx[take]
  if not len(xx):rec['components'].append(dict(bone=k,actualPixels=int(mask.sum()),matchedPixels=0,samples=0));continue
  F=bones[k][2];V,Z,_=bones[k];fi=br[j][0][yy,xx];bc=br[j][2][yy,xx];A=np.einsum('ij,ijk->ik',bc,V[F[fi]]);B=np.einsum('ij,ijk->ik',bc,Z[F[fi]])
  ss=[];pp=[];flags=[];af=[];ab=[]
  for muscle in keys:
   v,f,cl=source[muscle]
   with nd.Mesh(v,f)as M:d0,_,_,fl,_=M.query(A,threads=4)
   v,f,cl1=actual[muscle]
   with nd.Mesh(v,f)as M:d1,f1,b1,fl1,_=M.query(B,threads=4)
   # Sign only from proven closed source / raw actual, uncertain signs never used.
   s0=np.where(cl&(fl==0),d0,np.abs(d0));p0=np.where(cl1&(fl1==0),d1,np.abs(d1))
   ss.append(s0);pp.append(p0);flags.append((cl&(fl!=0)&(abs(d0)>1e-6))|(cl1&(fl1!=0)&(abs(d1)>1e-6)));af.append(f1);ab.append(b1)
  ss=np.asarray(ss);pp=np.asarray(pp);flags=np.asarray(flags);i0=ss.argmin(0);i1=pp.argmin(0);col=np.arange(len(A));smin=ss[i0,col];pmin=pp[i1,col];increase=pmin-smin
  gap=(smin<=.5)&(pmin>1)&(increase>.5)&~flags[i0,col]&~flags[i1,col];large=gap&(pmin>2)&(increase>1)
  comp=dict(bone=k,actualPixels=int(mask.sum()),matchedPixels=int(matched.sum()),samples=len(A),sourceNear=int((smin<=.5).sum()),newGap=int(gap.sum()),largeNewGap=int(large.sum()),sourceNearest=Counter(keys[t]for t in i0).most_common(),gapSourceNearest=Counter(keys[t]for t in i0[gap]).most_common(),gapActualNearest=Counter(keys[t]for t in i1[gap]).most_common())
  rec['components'].append(comp);print(yaw,comp,flush=True)
  heat[yy[gap],xx[gap]]=[255,174,20];heat[yy[large],xx[large]]=[255,30,60]
  seen=set()
  for i in np.argsort(-increase):
   if not gap[i]:continue
   j0=int(i0[i]);mu=keys[j0];v,f,_=actual[mu];fp=int(af[j0][i]);bary=ab[j0][i];loc=tuple(np.floor(A[i]).astype(int));u=(mu,loc)
   if u in seen:continue
   seen.add(u);witness.append(dict(yaw=yaw,bone=k,pixel=[int(xx[i]),int(yy[i])],boneSourceMm=A[i].tolist(),bonePosedMm=B[i].tolist(),sourceNearestMuscle=mu,poseNearestMuscle=keys[i1[i]],sourceDistanceMm=float(smin[i]),poseNearestDistanceMm=float(pmin[i]),sameSourceMusclePoseDistanceMm=float(pp[j0,i]),sourceSeparationIncreaseMm=float(increase[i]),posedMuscleFace=fp,posedMuscleBary=bary.tolist(),posedMuscleClosestMm=(bary@v[f[fp]]).tolist()))
 rows.append(rec)
 for cols,im0 in enumerate([normal[:,:,:3],heat]):
  a=Image.fromarray(im0);a.thumbnail((370,310));mont.paste(a,(cols*370,vi*330+20));dr.text((cols*370+4,vi*330+4),f'{yaw} '+('actual'if cols==0 else 'source-gap proxy'),fill='black')
mont.save(W/'source-relative-gap0600.jpg',quality=90);(W/'source-relative-gap0600.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,witnessCount=len(witness),releaseReady=False),indent=2));(W/'source-relative-gap-witness0600.json.gz').write_bytes(gzip.compress(json.dumps(witness,separators=(',',':')).encode(),mtime=0))
