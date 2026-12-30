"""Approximate smooth optimization distance fields from exact source
atlas. Actual neutral only; signed-grid values are not acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,vtk,time
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');D=Path('../../work1130/results');P=Path('/tmp/native-lat-field0200');S=s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);AT=Path('/tmp/atlas0530')
m=json.load(open(P/'manifest.json'));a=m['files']['sourceFloat32'];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];X=np.frombuffer(b,a['dtype']).reshape(a['shape']).astype(float)/S
q=np.load('../../work1100/results/neutral-humerus-distance-fixed1100.npz');sd=q['sourceSigned'];assert str(q['sourceSHA'])==H(b)
rig=json.load(open('../../work1100/results/rig-low-full1100.json'))['0'];h=rig['humerus'];rv=Rotation.from_quat(h['q']).as_rotvec();center=np.array(h['rest'])/S;sel=sd<50;z0=X[sel]
z1=np.fromfile(D/'axis-fixed-25-margin1130.f32','<f4').reshape(-1,3).astype(float)/S;z2=np.fromfile(D/'axis-slide-30-margin1130.f32','<f4').reshape(-1,3).astype(float)/S
take=(N(z1-X)>1e-4)|(N(z2-X)>1e-4);pts=np.r_[X[take],z1[take],z2[take]]
step=3.;lo=np.floor((pts.min(0)-20)/step)*step;hi=np.ceil((pts.max(0)+20)/step)*step;axes=[np.arange(x,y+step/2,step)for x,y in zip(lo,hi)];shape=tuple(len(a)for a in axes);print('extended static grid',shape,'lo/hi',lo,hi,flush=True);G=np.stack(np.meshgrid(*axes,indexing='ij'),-1).reshape(-1,3)
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids={r['id']:r for r in atlas['verified']};assert atlas['allPassed'];bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
ident={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
def sd0(b,q):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
def grid(b,q):
 out=[]
 for st in range(0,len(q),30000):out.append(sd0(b,q[st:st+30000]))
 return np.concatenate(out)if out else np.empty(0)
hgrid=np.full(len(G),60.,np.float32);sgrid=np.full(len(G),25.,np.float32);meta=[];start=time.monotonic()
for name,fn in bones.items():
 if name=='humerus':continue
 data=(AT/fn).read_bytes();assert H(data)==ids[fn[:-4]]['sha256'];b=Bone(fn,ident)
 # Avoid large far-field computation. SDF only needed within 50mm of
 # the humerus, or 20mm of the stationary obstacles.
 pad=55 if name=='humerus'else 22;dist=N(np.maximum(np.maximum(b.lo-G,G-b.hi),0));ii=np.flatnonzero(dist<pad)
 if not len(ii):continue
 v=grid(b,G[ii])
 if name=='humerus':hgrid[ii]=v
 else:sgrid[ii]=np.minimum(sgrid[ii],v)
 row={'bone':name,'gridPoints':len(ii),'minSigned':float(v.min()),'sourceSHA':H(data),'seconds':time.monotonic()-start};print(row,flush=True);meta.append(row)
# Store common approximate fields; exact bone audit remains independent.
path=D/'neutral-static-grid1130.npz';np.savez_compressed(path,hum=hgrid.reshape(shape),static=sgrid.reshape(shape),lo=lo,step=step,center=center,rv=rv);(D/'neutral-static-grid1130.json').write_text(json.dumps({'scope':__doc__,'shape':shape,'gridSHA':H(path.read_bytes()),'arraySHA':{'hum':H(hgrid.tobytes()),'static':H(sgrid.tobytes())},'rows':meta,'releaseReady':False},indent=2));print('DONE',path,H(path.read_bytes()),flush=True)
