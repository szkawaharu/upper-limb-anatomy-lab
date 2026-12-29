"""Compute baseline per-vertex/incident-triangle geometric clearance from
both native neighbors, all stock muscles, corrected trap, and 82 bones.
This is a conservative computational motion guard; all exact collision
and shape tests still required. No anatomical pin reassignment."""
from pathlib import Path
import numpy as np,json,hashlib,re,time,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');P=Path('/tmp/native-lat-field0200');S=.00555;s=S;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();AT=Path('/tmp/atlas0530')
m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);nlat=len(L);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936';labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];raw=np.r_[L,B];p=D/'localarap-risk-revert-40800.npz';assert H(p.read_bytes())=='e11253d16540794582ad4796a6ebcdc70c24bae61c07a7890eca9ff2f2c774f7';z=np.load(p);raw[z['index']]=z['position'];V=raw.astype(float)/S
ff=np.r_[F,G+nlat];lab=np.r_[labels,np.full(len(B),10)];parts=np.array([0,7,8,9,10]);sel=np.isin(lab,parts);maxD=12.
df=np.full(len(V),np.float32(maxD));db=df.copy();near=np.full(len(V),-1,np.int16);bnear=near.copy();rows=[];obs=[]
def sdf(b,pts):
 if not len(pts):return np.empty(0)
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));p.SetPolys(cells)
 # Explicit triangle polydata maintains exact source triangle coordinates.
 return p
def update(k,v,f,mask):
 st=time.monotonic();lo=v.min(0);hi=v.max(0);ids=np.flatnonzero(mask) # bbox next
 ids=ids[N(np.maximum(np.maximum(lo-V[ids],V[ids]-hi),0))<=df[ids]]
 if not len(ids):return
 b=vtk.vtkImplicitPolyDataDistance();p=poly(v,f);b.SetInput(p);d=np.abs(sdf(b,V[ids]));good=d<df[ids];df[ids[good]]=d[good];near[ids[good]]=len(obs);obs.append(k);rows.append({'mesh':k,'checked':len(ids),'updated':int(good.sum()),'minDistanceMm':float(d.min()),'sec':time.monotonic()-st});print(rows[-1],flush=True)
# native components and serratus, exclude own. The 31 tiny source components
# are retained as distinct obstacles, not deactivated.
for k in np.unique(lab):
 f=ff[(lab[ff]==k).all(1)];I=np.unique(f);m0=np.full(len(V),-1,int);m0[I]=np.arange(len(I));update('native-'+str(k),V[I],m0[f],sel&(lab!=k))
# all other original stock muscles
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'] and len(rr['source'])==17;pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
for r in rr['source']:
 k=r['id']
 if k in ('v59Lat','v58Serratus'):continue
 v=get(S0,pose['files'][k],'<f4').astype(float)/S;f=get(S0/'reference',r['files']['faces'],'<u4');update(k,v,f,sel)
t=np.load('../../work0730/results/trap87-corrected0730.npz');print('trap keys', t.files,flush=True)
# corrected trap vertices hash verified independently inside prior proof
for k in t.files: print(k,t[k].shape,t[k].dtype,flush=True)
# actual corrected native trap AABB verified disjoint previously, include if key names available
if 'position' in t and 'faces' in t:
 assert H(t['position'].astype('<f4').tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c';update('correctedTrap',t['position'].astype(float)/S,t['faces'],sel)
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open('../results/rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
for i,(name,fn) in enumerate(bones.items()):
 data=(AT/fn).read_bytes();rr0=ids0[fn[:-4]];assert H(data)==rr0['sha256'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr0['gitBlobSha1']
 b=Bone(fn,rig.get(name,identity));p=b.back(V);ids=np.flatnonzero(sel&(N(np.maximum(np.maximum(b.lo-p,p-b.hi),0))<=db));d=np.maximum(sdf(b.d,p[ids]),0);g=d<db[ids];db[ids[g]]=d[g];bnear[ids[g]]=i
 if len(ids):print('bone',name,len(ids),int(g.sum()),flush=True)
# For each incident face, triangle-distance lower bound from vertex distance
# by triangle diameter. Clip each vertex to minimum incident face bound.
e=N(V[ff[:,[1,2,0]]]-V[ff]);diam=e.max(1)
def incident(d):
 # each vertex can cover full face at most diameter; choose strongest lower bound
 face=np.maximum(d[ff].max(1)-diam,0);out=d.copy();np.minimum.at(out,ff.ravel(),np.repeat(face,3));return out,face
dm,fm=incident(df);dp,fp=incident(db)
quant=lambda x:np.quantile(x,[0,.1,.5,.9,1]).tolist()
res=[]
for k in parts:
 ids=lab==k;res.append({'part':int(k),'vertices':int(ids.sum()),'otherSurface':quant(df[ids]),'bone':quant(db[ids]),'incidentSurface':quant(dm[ids]),'incidentBone':quant(dp[ids]),'guardFreeAbove1':int((ids&(np.minimum(dm,dp)>1)).sum())})
np.savez_compressed(O/'root-clearance0830.npz',other=df,bone=db,incidentOther=dm,incidentBone=dp,faceOther=fm,faceBone=fp,nearest=near,boneNearest=bnear,obstacleNames=np.array(obs),boneNames=np.array(list(bones)))
(O/'root-clearance0830.json').write_text(json.dumps({'scope':__doc__,'parts':res,'muscleRows':rows,'boneCount':len(bones),'releaseReady':False},indent=2));print('complete',json.dumps(res,indent=2),flush=True)
