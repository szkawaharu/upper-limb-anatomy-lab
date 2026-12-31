"""Collect exact baseline closest-point witnesses for fixed clavicle samples
inside original middle-trap at135. Enforce conservative moved-witness
norm-ball bound during fresh candidate solve. Never start from failed shape."""
from pathlib import Path
import json,hashlib,numpy as np,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0600');S=.00555;base='middle-shoulder-gap-b0130-hybrid';reject='middle-visible-clavicle0600-a-hybrid'
A=D/(base+'-part');B=D/(reject+'-part');qa=json.load(open(A/'receipt.json'));qb=json.load(open(B/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def read(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
X=read(A/'middle-source-mm.bin','<f8',qa['sourceMmSHA']);F=read(A/'middle-faces.bin','<u4',qa['facesSHA']);V0=read(A/'middle-decoded.bin','<f8',qa['decodedSHA'])/S;V1=read(B/'middle-decoded.bin','<f8',qb['decodedSHA'])/S;assert np.array_equal(F,read(B/'middle-faces.bin','<u4',qb['facesSHA']))
v=read(A/'middle-source-original.bin','<f8',qa['sourceAtlasSHA']);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];K=read(A/'middle-source-faces.bin','<u4',qa['sourceFacesSHA'])
rig=json.load(open('/tmp/stock-broad0300/receipt.json'));r=next(x['meta']['bones']['clavicle']for x in rig['poses']if x['angle']==135)
p=Path('/tmp/atlas0530/FMA13322.stl');atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));assert H(p.read_bytes())==next(x['sha256']for x in atlas['verified']if x['id']==p.stem)
rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);C=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];FF=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
Z=Rotation.from_quat(r['q']).apply(C-np.array(r['rest'])/S)+np.array(r['p'])/S;lo=np.minimum(V0.min(0),V1.min(0))-1;hi=np.maximum(V0.max(0),V1.max(0))+1;ii=np.flatnonzero(((Z[FF].min(1)<=hi)&(Z[FF].max(1)>=lo)).all(1));T=FF[ii];I=np.unique(T);E=np.unique(np.sort(T[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def samples(a):return np.vstack([a[I],a[E].mean(1),a[T].mean(1)])
a=samples(C);b=samples(Z);sel=((b>=lo)&(b<=hi)).all(1);a=a[sel];b=b[sel]
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,K)as M:ds,_,_,fls,_=M.query(a,threads=4)
with nd.Mesh(V0,F)as M:d0,f0,c0,fl0,_=M.query(b,threads=4)
with nd.Mesh(V1,F)as M:d1,f1,c1,fl1,_=M.query(b,threads=4)
x=np.maximum(-d0,0)-np.maximum(-ds,0);y=np.maximum(-d1,0)-np.maximum(-ds,0);bad=(y>np.maximum(x,.1)+1e-6);assert int(bad.sum())==16
use=(d0<0)&(fl0==0)&(fls==0);rows=[]
for i in np.flatnonzero(use):
 f=F[f0[i]];w=c0[i];C0=w@V0[f];src=w@X[f];rv=b[i]-C0;radius=max(-float(d0[i]),max(-float(ds[i]),0)+.1)
 assert np.linalg.norm(rv)<=radius+1e-8
 rows.append(dict(source=src.tolist(),closest=C0.tolist(),query=b[i].tolist(),r=rv.tolist(),radius=radius,baselineDepth=float(-d0[i]),rawReserve=max(-float(ds[i]),0),failedA=bool(bad[i]),face=int(f0[i]),bary=w.tolist()))
q=dict(scope=__doc__,base=base,rejected=reject,points=len(b),baselineInsideWitnesses=len(rows),failedA=int(bad.sum()),rows=rows,releaseReady=False);(G/'middle-clavicle-reciprocal-ball0600.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='rows'})
