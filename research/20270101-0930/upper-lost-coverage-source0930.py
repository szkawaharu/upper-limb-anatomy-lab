"""Actual measured135 native-ID newly exposed bone pixels after replacing
only upper trapezius. Reproject exact original bone geometry onto matching
native pixels, then compare source upper, stock upper, candidate B signed
distances. Source-relative diagnostic, not a requirement to hide bone."""
from pathlib import Path
import numpy as np,json,hashlib,ctypes as ct,importlib.util,gzip,re
from scipy.spatial.transform import Rotation
C=Path('../grid0930');D=Path('research/20270101-0930');R=Path('/tmp/stock-midpoint0030');P=Path('../grid1400/upper-contact-h3-bidirectional-b0130-part');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));pose=next(r for r in sr['poses']if r['angle']==135);rig=pose['meta']['bones'];m=json.load(open(C/'d3/manifest.json'));assert rig==m['rig']['135']
atlas={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));boneIds={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'};boneIds.update({x['id']:Path(x['file']).stem for x in mm})
so=C/'fast-raster.so';lib=ct.CDLL(str(so.resolve()));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def fast(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4')
 d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
def bone(k):
 id=boneIds[k];raw=(Path('/tmp/atlas0530')/(id+'.stl')).read_bytes();assert H(raw)==atlas[id]['sha256'];n=int.from_bytes(raw[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);s=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=np.arange(len(s)).reshape(-1,3);r=rig.get(k);y=Rotation.from_quat(r['q']).apply(s-np.array(r['rest'])/S)+np.array(r['p'])/S if r else s.copy();return s,y,f
sample=[];coverage=[];allExposed=[]
for group in ['A','B']:
 p=C/group;rep=json.load(open(p/'receipt.json'));assert rep['complete'];legend=rep['legend'];col=np.array(legend['muscle:right:v59TrapUpper'])
 for yaw in sorted({x['yaw']for x in rep['frames']}):
  im={}
  for mode in ['stock','upper135']:
   f=next(x for x in rep['frames']if x['yaw']==yaw and x['mode']==mode and x['pass']=='identifier');c=f['camera'];assert f['bones']==rig;raw=(p/(f['name']+'.rgba')).read_bytes();assert H(raw)==f['capture']['sha'];im[mode]=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
  upper=np.all(im['stock']==col,axis=-1)
  for name,col in legend.items():
   if not name.startswith('bone:'):continue
   k=name.split(':')[-1];mask=upper&np.all(im['upper135']==np.array(col),axis=-1)
   if not mask.any():continue
   allExposed.append(dict(yaw=yaw,boneID=name,pixels=int(mask.sum())))
   if k not in boneIds or (k in ['scapula','humerus','clavicle'] and not name.startswith('bone:right:')):continue
   bs,bp,bf=bone(k);fi,depth,bc=fast(bp*S,bf,c);match=mask&(fi>=0)&np.isfinite(depth);yy,xx=np.where(match);bary=bc[yy,xx];faces=fi[yy,xx];source=np.einsum('ij,ijk->ik',bary,bs[bf[faces]]);posed=np.einsum('ij,ijk->ik',bary,bp[bf[faces]]);dedup={}
   for i,x in enumerate(source):dedup.setdefault(tuple(np.floor(x).astype(int)),i)
   for i in dedup.values():sample.append(dict(yaw=yaw,bone=k,pixel=[int(xx[i]),int(yy[i])],boneSourceMm=source[i].tolist(),bonePosedMm=posed[i].tolist(),boneRawTriangle=int(faces[i]),boneBary=bary[i].tolist()))
   coverage.append(dict(yaw=yaw,bone=k,nativePixels=int(mask.sum()),cpuMatched=int(match.sum()),selected=len(dedup)));print(yaw,k,int(mask.sum()),int(match.sum()),len(dedup),flush=True)
def qsrc(n,t,h):
 r=json.load(open(P/'receipt.json'));b=(P/f'trap-{n}.bin').read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
X=qsrc('source-original','<f8','sourceSHA');F0=qsrc('source-faces','<u4','sourceFacesSHA');Y=qsrc('decoded','<f8','decodedSHA')/S;F=qsrc('faces','<u4','facesSHA');rec=next(x for x in sr['source']if x['id']=='v59TrapUpper')
def rd(p,r,t):b=(p/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,t).reshape(-1,3)
stock=rd(R,pose['files']['v59TrapUpper'],'<f4').astype(float)/S;sf=rd(R/'reference',rec['files']['faces'],'<u4')
src=np.asarray([r['boneSourceMm']for r in sample]);pos=np.asarray([r['bonePosedMm']for r in sample]);spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
if len(sample):
 with nd.Mesh(X,F0)as M:ds,fi,bc,fs,_=M.query(src,threads=3)
 with nd.Mesh(stock,sf)as M:dd,_,_,f0,_=M.query(pos,threads=3)
 with nd.Mesh(Y,F)as M:dp,fp,bp,fl,_=M.query(pos,threads=3)
 for i,r in enumerate(sample):
  unc=bool((fs[i]!=0 and abs(ds[i])>1e-6)or(f0[i]!=0 and abs(dd[i])>1e-6)or(fl[i]!=0 and abs(dp[i])>1e-6));gap=not unc and ds[i]<=.5 and dp[i]>1 and dp[i]-ds[i]>.5
  r.update(sourceNearMm=float(ds[i]),stockMm=float(dd[i]),actualBMm=float(dp[i]),sourceParent=int(fi[i]),sourceBary=bc[i].tolist(),muscleSourceMm=(bc[i]@X[F0[fi[i]]]).tolist(),actualBChild=int(fp[i]),actualBBary=bp[i].tolist(),uncertain=unc,sourceGapProxy=bool(gap))
bins={}
for r in sorted(sample,key=lambda x:-(x['actualBMm']-x['sourceNearMm'])):
 if r['sourceGapProxy']:bins.setdefault((r['bone'],*np.floor(r['boneSourceMm']).astype(int)),r)
rows=[]
for bone in sorted({r['bone']for r in sample}):
 a=[r for r in sample if r['bone']==bone];rows.append(dict(bone=bone,selected=len(a),uncertain=sum(x['uncertain']for x in a),sourceGapProxy=sum(x['sourceGapProxy']for x in a),uniqueSourceGapProxy=sum(r['bone']==bone for r in bins.values()),clearanceIncreaseGT05=sum(not x['uncertain']and x['actualBMm']-x['stockMm']>.5 for x in a)))
q=dict(scope=__doc__,allNativeExposedPixels=allExposed,coverage=coverage,selected=len(sample),rows=rows,uniqueTargetSourcePoints=len(bins),witnesses=list(bins.values()),releaseReady=False);(D/'upper-lost-coverage-source0930.json').write_text(json.dumps(q,indent=2));print(rows)
