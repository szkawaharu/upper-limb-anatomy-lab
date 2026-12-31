"""Original refined upper-trapezius vertex/edge/face center coordinates
under actual 135-degree rig. Full 82 closed source bones, original
source-depth reserve and native oriented ray/unsigned nearest audit.
Ideal chart samples (source material points), not complete triangle,
physical-device or medical acceptance. Historical cut samples use original
chords, explicitly measured; same source identities."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,re,sys,importlib.util,time
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('t','research/20261231-1400/trap-grid-screen1400.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;X=t.X;F=t.F;C=t.C;S=t.S;D=t.D;H=t.H;ts=time.time()
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
sample=lambda x:np.concatenate([x,x[E].mean(1),x[F].mean(1)])
X0=sample(X);old=sample(t.Y);N=len(X0);modes=sys.argv[1:];Y={'old':old};identity={'old':H(t.target.tobytes())}
for k in modes:
 z=np.load(D/(k+'.npz'));j,w=g.weights(X0,z['lo'],z['n'],float(z['step']));a=np.einsum('ij,ijk->ik',w,z['field'][j]);assert np.max(np.abs(a[:len(X)]*S-z['position'].astype(float)))<5e-7;Y[k]=a;identity[k]=H(z['field'].tobytes())
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(x['meta']['bones']for x in r['poses']if x['angle']==135)
def mesh(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();b=rd.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(b.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(b)
 return v,f
rows=[];summary={k:{'bad':0,'new':0,'worse':0,'unresolved':0,'maxExtraMm':0.,'severitySquared':0.}for k in Y}
# For each query inside AABB only, depth cannot be positive outside bbox.
def depth(mesh,p,lo,hi):
 ids=np.flatnonzero(np.all((p>=lo)&(p<=hi),axis=1));d=np.zeros(N);n=0
 if len(ids):
  ds,fs,bc,flag,w=mesh.query(p[ids],threads=2);d[ids]=np.maximum(-ds,0);n=int(((flag!=0)&(np.abs(ds)>1e-6)).sum())
 return d,n
for b,fn in bones.items():
 V,Fb=mesh(fn);lo=V.min(0);hi=V.max(0);rot=Rotation.from_quat(rig[b]['q'])if b in rig else Rotation.identity();p=np.array(rig[b]['p'])/S if b in rig else np.zeros(3);rest=np.array(rig[b]['rest'])/S if b in rig else np.zeros(3)
 posed={k:rot.inv().apply(y-p)+rest for k,y in Y.items()}
 if not any(np.any(np.all((a>=lo)&(a<=hi),axis=1))for a in posed.values()):continue
 with nd.Mesh(V,Fb)as m:
  d0,n0=depth(m,X0,lo,hi);prev=None;out={}
  for k,a in posed.items():
   d,n=depth(m,a,lo,hi);v=d-d0;sel=v>.1;dep=np.maximum(v-.1,0);bad=int(sel.sum())
   q={'bad':bad,'maxExtraMm':float(v.max(initial=0)),'severitySquared':float(dep@dep),'unresolved':n+n0}
   if prev is None:prev=v;q.update(new=0,worse=0)
   else:q.update(new=int((sel&(prev<=.1)).sum()),worse=int((v>np.maximum(prev,.1)+1e-6).sum()))
   out[k]=q
   for z in ['bad','new','worse','unresolved','severitySquared']:summary[k][z]+=q[z]
   summary[k]['maxExtraMm']=max(summary[k]['maxExtraMm'],q['maxExtraMm'])
  rows.append({'bone':b,'modes':out});print(b,{k:v['bad']for k,v in out.items()},flush=True)
out={'scope':__doc__,'angle':135,'sourceSHA':t.r['sourceRestSHA'],'sourceSampleCount':N,'identities':identity,'rows':rows,'summary':summary,'seconds':time.time()-ts,'releaseReady':False};(D/'trap-bone-audit1400.json').write_text(json.dumps(out,indent=2));print('SUMMARY',summary,flush=True)
