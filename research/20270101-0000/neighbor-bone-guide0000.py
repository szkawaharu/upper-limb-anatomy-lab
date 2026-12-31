"""Source-relative posterior scapula correction guide at measured 134.5°.
Numerical signed depths screen and soft directions only, not exact gate."""
from pathlib import Path
import json,sys,numpy as np,hashlib,importlib.util,vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0000');S=.00555;tag=sys.argv[1];P=D/(tag+'-parts');k='v60DeltPost';r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']==k);H=lambda x:hashlib.sha256(x).hexdigest()
def rd(n,t,key):b=(P/f'{k}-{n}.bin').read_bytes();assert H(b)==r[key];return np.frombuffer(b,t).reshape(-1,3)
X0=rd('source-mm','<f8','sourceMmSHA');Y0=rd('decoded','<f8','decodedSHA')/S;F=rd('faces','<u4','facesSHA')
X=np.vstack([X0,X0[F].mean(1)]);Y=np.vstack([Y0,Y0[F].mean(1)]);sr=json.load(open('/tmp/stock-neighbor0000/receipt.json'));rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==134.5);b=rig['scapula'];rot=Rotation.from_quat(b['q']);Q=rot.inv().apply(Y-np.array(b['p'])/S)+np.array(b['rest'])/S
p=Path('/tmp/atlas0530/FMA13395.stl');receipt=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in receipt['verified']if x['id']==p.stem);assert H(p.read_bytes())==a['sha256'];v=vtk.vtkSTLReader();v.SetFileName(str(p));v.Update();o=v.GetOutput();assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);vv=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(vv[:,0]+14),1.7/S+vv[:,2]-1341,vv[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4')
sel=np.flatnonzero(((Q>=V.min(0)-.5)&(Q<=V.max(0)+.5)).all(1));spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,Fb)as M:ds,_,_,f0,_=M.query(X[sel],threads=3);d,f,bc,f1,_=M.query(Q[sel],threads=3)
delta=np.maximum(-d,0)-np.maximum(-ds,0);rel=Q[sel]-np.einsum('ij,ijk->ik',bc,V[Fb[f]]);u=rot.apply(rel/np.maximum(np.linalg.norm(rel,axis=1)[:,None],1e-30)*np.sign(d)[:,None]);good=(delta>.085)&(f0==0)&(f1==0)
rows=[];seen=set()
for i in np.argsort(-delta):
 if not good[i]:continue
 j=sel[i];key=tuple(np.floor(X[j]/.6).astype(int))
 if key in seen:continue
 seen.add(key);t=u[i]*max(delta[i]-.045,.03);rows.append(dict(muscle=k,source=X[j].tolist(),current=Y[j].tolist(),safeDelta=t.tolist(),safeAlpha=1.,visibilityWeight=float((delta[i]-.045)**1.5),additionalDepthMm=float(delta[i]),sourcePointIndex=int(j)))
out=dict(scope=__doc__,kind='crease',candidate=tag,rows=rows,screenPoints=len(sel),adverse=int((delta>.1).sum()),maxExtra=float(delta.max()),releaseReady=False);(G/'neighbor-bone-guide0000.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='rows'},'guide',len(rows))
