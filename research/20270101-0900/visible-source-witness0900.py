"""Native-ID matched CPU bone projection to source-space diagnostic witnesses.
Persistent shoulder pixels and newly visible bone previously covered by LAT/serratus.
Original source and posed distance for corresponding muscle, not proof of
anatomical coverage, not permission to move source attachments or hide bone.
Sample one per 1mm source bin per view. No release or physical-device claim."""
from pathlib import Path
import numpy as np,json,sys,hashlib,ctypes as ct,subprocess,importlib.util,gzip,re
from scipy.spatial.transform import Rotation
D=Path('research/20270101-0900');C=Path('../grid0900/ci');L=Path('../grid0900/samebody');R=Path('/tmp/stock-broad0300');P=Path('/tmp/native-lat-field0200');A=Path('../grid0830/serratus');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);manifest=json.load(open(L/'manifest.json'));atlas={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']}
boneIds={'scapula':'FMA13395','humerus':'FMA23130','clavicle':'FMA13322'};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));boneIds.update({x['id']:Path(x['file']).stem for x in mm if x['id'].startswith(('R','L','cart'))})
so=Path('/tmp/fast-raster0900.so');subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC','-o',str(so),'research/20261231-1730/fast-raster1730.cpp'],check=True);lib=ct.CDLL(str(so));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def fast(V,F,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=V-np.array(c['target']);v=np.ascontiguousarray(np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom'],v@z],'<f8');f=np.ascontiguousarray(F,'<u4')
 d=np.empty((c['h'],c['w']),'<f8');i=np.empty(d.shape,'<i4');b=np.empty(d.shape+(3,),'<f8');fptr(v.ctypes.data,f.ctypes.data,len(f),0,0,c['w'],c['h'],d.ctypes.data,i.ctypes.data,b.ctypes.data);return i,d,b
def bone(k):
 id=boneIds[k];raw=(Path('/tmp/atlas0530')/(id+'.stl')).read_bytes();assert H(raw)==atlas[id]['sha256'];n=int.from_bytes(raw[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);s=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=np.arange(len(s)).reshape(-1,3);r=pose['meta']['bones'].get(k);y=Rotation.from_quat(r['q']).apply(s-np.array(r['rest'])/S)+np.array(r['p'])/S if r else s.copy();return s,y,f
def unpack(p,r,dt):
 x=(p/r['name']).read_bytes();assert H(x)==r['sha'];return np.frombuffer(x,dt).reshape(-1,3)
sample=[];coverage=[]
for a in json.load(open(C/'artifacts.json')):
 group=a['group'];folder=C/group;rep=json.load(open(folder/'receipt.json'));assert rep['complete'];legend=rep['legend'];la=np.array(legend['muscle:right:v59Lat']);se=np.array(legend['muscle:right:v58Serratus'])
 for view in sorted({f['view']for f in rep['frames']}):
  images={}
  for state in ['stock','both']:
   f=next(f for f in rep['frames']if f['view']==view and f['state']==state and f['pass']=='id');c=f['r']['camera'];assert f['r']['bones']==pose['meta']['bones'];raw=(folder/(view+'-'+state+'-id.rgba')).read_bytes();assert H(raw)==f['r']['capture']['sha'];images[state]=np.frombuffer(raw,'u1').reshape(c['h'],c['w'],4)[::-1,:,:3]
  stock=images['stock'];both=images['both'];sl=np.all(stock==la,axis=-1);ss=np.all(stock==se,axis=-1)
  for name,col in legend.items():
   if not name.startswith('bone:'):continue
   k=name.split(':')[-1]
   if k not in boneIds or (k in ['scapula','humerus','clavicle'] and not name.startswith('bone:right:')):continue
   s0=np.all(stock==col,axis=-1);b0=np.all(both==col,axis=-1)
   persist=s0&b0 if k in ['scapula','humerus','clavicle'] else np.zeros_like(b0)
   new=(sl|ss)&b0
   if not (persist.any() or new.any()):continue
   bs,bp,bf=bone(k);fi,depth,bc=fast(bp*S,bf,c)
   for kind,mask in [('persistentShoulder',persist),('newBoneFromLATorSerratus',new)]:
    if not mask.any():continue
    match=mask&(fi>=0)&np.isfinite(depth);yy,xx=np.where(match);bary=bc[yy,xx];faces=fi[yy,xx];source=np.einsum('ij,ijk->ik',bary,bs[bf[faces]]);posed=np.einsum('ij,ijk->ik',bary,bp[bf[faces]])
    bins={};
    for i in range(len(xx)):
     prior='v59Lat' if sl[yy[i],xx[i]] else 'v58Serratus' if ss[yy[i],xx[i]] else None
     key=(prior,*np.floor(source[i]).astype(int));bins.setdefault(key,i)
    for i in bins.values():sample.append(dict(view=view,kind=kind,bone=k,pixel=[int(xx[i]),int(yy[i])],boneSourceMm=source[i].tolist(),bonePosedMm=posed[i].tolist(),boneRawTriangle=int(faces[i]),boneBary=bary[i].tolist(),stockOccluder='v59Lat'if sl[yy[i],xx[i]]else 'v58Serratus'if ss[yy[i],xx[i]]else None))
    coverage.append(dict(view=view,bone=k,kind=kind,nativePixels=int(mask.sum()),cpuMatched=int(match.sum()),selected=len(bins)))
    print(view,k,kind,int(mask.sum()),int(match.sum()),len(bins),flush=True)
n=len(sample);src=np.array([x['boneSourceMm']for x in sample]);pos=np.array([x['bonePosedMm']for x in sample]);print('selected',n,flush=True)
nds=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(nds);nds.loader.exec_module(nd)
SM=[];AM=[];TM=[];SF=[];AF=[];TF=[];Sfi=[];Afi=[];Ab=[]
names=[r['id']for r in sr['source']]
def getraw():
 m=json.load(open(P/'manifest.json'));out=[]
 for k in ['sourceFloat32','faces']:
  a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];out.append(np.frombuffer(b,a['dtype']).reshape(a['shape']))
 return out[0].astype(float)/S,out[1]
for rec in sr['source']:
 k=rec['id'];rest=unpack(R/'reference',rec['files']['rest'],'<f4').astype(float)/S;faces=unpack(R/'reference',rec['files']['faces'],'<u4');stock=unpack(R,pose['files'][k],'<f4').astype(float)/S;source,sourceF=rest,faces;actual,actualF=stock,faces
 if k=='v59Lat':source,sourceF=getraw();r=manifest['rows'][0]
 elif k=='v58Serratus':source=np.fromfile(A/'canonicalSourceMm.bin','<f8').reshape(-1,3);sourceF=np.fromfile(A/'faces.bin','<u4').reshape(-1,3);r=manifest['serratus']
 if k in ['v59Lat','v58Serratus']:
  def f(k,h,t):
   b=(L/r[k]).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
  high=f('hi','highSHA','<f4');low=f('lo','lowSHA','<f4');actual=(high.astype(float)+low)/S;actualF=f('f','fSHA','<u4')
 with nd.Mesh(source,sourceF)as M:d0,i0,b0,f0,_=M.query(src,threads=3)
 with nd.Mesh(actual,actualF)as M:d1,i1,b1,f1,_=M.query(pos,threads=3)
 if k in ['v59Lat','v58Serratus']:
  with nd.Mesh(stock,faces)as M:d2,i2,b2,f2,_=M.query(pos,threads=3)
 else:d2=d1;f2=f1
 SM.append(d0);AM.append(d1);TM.append(d2);SF.append(f0);AF.append(f1);TF.append(f2);Sfi.append(i0);Afi.append(i1);Ab.append(b1);print('distance',k,flush=True)
SM,AM,TM,SF,AF,TF,Sfi,Afi,Ab=map(np.asarray,[SM,AM,TM,SF,AF,TF,Sfi,Afi,Ab]);a=np.argmin(SM,axis=0);b=np.argmin(AM,axis=0);col=np.arange(n)
for i,x in enumerate(sample):
 k=names.index(x['stockOccluder'])if x['stockOccluder'] else a[i];unc=bool((SF[a[i],i]!=0 and abs(SM[a[i],i])>1e-6)or(AF[b[i],i]!=0 and abs(AM[b[i],i])>1e-6)or(SF[k,i]!=0 and abs(SM[k,i])>1e-6)or(AF[k,i]!=0 and abs(AM[k,i])>1e-6)or(TF[k,i]!=0 and abs(TM[k,i])>1e-6));gap=SM[a[i],i]<=.5 and AM[b[i],i]>1 and AM[b[i],i]-SM[a[i],i]>.5 and not unc
 x.update(sourceNearestMuscle=names[a[i]],bothNearestMuscle=names[b[i]],sourceNearestMm=float(SM[a[i],i]),bothNearestMm=float(AM[b[i],i]),sameMuscle=names[k],sourceSameMm=float(SM[k,i]),stockSameMm=float(TM[k,i]),bothSameMm=float(AM[k,i]),sourceFace=int(Sfi[k,i]),posedFace=int(Afi[k,i]),posedBary=Ab[k,i].tolist(),uncertain=unc,newSourceGapProxy=bool(gap))
rows=[]
for kind in ['persistentShoulder','newBoneFromLATorSerratus']:
 for k in sorted({x['bone']for x in sample if x['kind']==kind}):
  rr=[x for x in sample if x['kind']==kind and x['bone']==k];g=[x for x in rr if x['newSourceGapProxy']];new=[x for x in rr if not x['uncertain'] and x['bothSameMm']-x['stockSameMm']>.5];count={}
  for x in g:count[x['sourceNearestMuscle']]=count.get(x['sourceNearestMuscle'],0)+1
  rows.append(dict(kind=kind,bone=k,selected=len(rr),sourceGapProxy=len(g),sameMuscleClearanceIncreaseGT05=len(new),uncertain=sum(x['uncertain']for x in rr),newGapSourceNearestMuscle=count))
w=[x for x in sample if x['newSourceGapProxy']or(x['kind']=='newBoneFromLATorSerratus'and not x['uncertain'] and x['bothSameMm']-x['stockSameMm']>.5)]
q=dict(scope=__doc__,coverage=coverage,selected=n,rows=rows,witnessCount=len(w),releaseReady=False)
(D/'visible-source-witness0900.json').write_text(json.dumps(q,indent=2));(D/'visible-source-witness0900.json.gz').write_bytes(gzip.compress(json.dumps(w,separators=(',',':')).encode(),mtime=0));print(rows,flush=True)
