"""Source-relative scapular contact for the five shared-field neighbors at
30 degrees. All affected samples mapped back into the actual scapula
frame; original source pins tracked, not presumed free."""
from pathlib import Path
import numpy as np,json,hashlib,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
D=Path('work0330');R=Path('/tmp/stock-trap0330');O=Path('work0400/results');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);keys=('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower');tag='shared-fit-0.5-local0.8-local2.5';rig=json.load(open(D/'payload/trap-compare-manifest.json'))['rig']['30']['scapula'];rot=Rotation.from_quat(rig['q']);p=np.array(rig['p'])/S;rest=np.array(rig['rest'])/S;back=lambda v:rot.inv().apply(v-p)+rest
r=vtk.vtkSTLReader();r.SetFileName('/tmp/atlas0530/FMA13395.stl');r.Update();b=r.GetOutput();z=vtk_to_numpy(b.GetPoints().GetData()).astype(float);z=np.c_[-(z[:,0]+14),1.70/S+z[:,2]-1341,z[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(z,deep=True));b.Modified();sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(b);lo=z.min(0);hi=z.max(0)
def signed(Q):
 # source distance values only needed when posed within bone; outside
 # source AABB penetration is exactly zero.
 m=((Q>=lo-3)&(Q<=hi+3)).all(1);v=np.full(len(Q),np.inf);v[m]=[sd.EvaluateFunction(t)for t in Q[m]];return v
rows=[];step=0;centers=[]
for k in keys:
 X=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');C=(w==0)|(w==1);Q=np.fromfile(R/f'{k}-30.f32','<f4').reshape(-1,3).astype(float)/S;Y=np.fromfile(O/f'{k}-{tag}-30.f32','<f4').reshape(-1,3).astype(float)/S;E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);sample=lambda v:np.concatenate([v,v[E].mean(1),v[F].mean(1)]);owner=np.r_[C,C[E].all(1),C[F].all(1)];x=sample(X);q=sample(back(Q));y=sample(back(Y));d0=signed(x);d1=signed(q);d2=signed(y);dep=lambda v:np.maximum(-v,0);old=dep(d1)-dep(d0);now=dep(d2)-dep(d0);bad=np.flatnonzero(now>.1);new=np.flatnonzero((now>.1)&(old<=.1));bv=bad[bad<len(X)];nv=new[new<len(X)];qtl=lambda v:np.quantile(v,[0,.1,.5,.9,1]).tolist()if len(v) and np.isfinite(v).all()else []
 row={'muscle':k,'oldBad':int((old>.1).sum()),'candidateBad':len(bad),'newBad':len(new),'fullyPinnedBadSamples':int(owner[bad].sum()),'fullyPinnedNewSamples':int(owner[new].sum()),'badVertices':len(bv),'newBadVertices':len(nv),'maxExtraMm':float(now.max(initial=0)),'sourceSignedDistanceQuantileFiniteMm':qtl(d0[new][np.isfinite(d0[new])]),'sourceFarBeyond3mmAABB':int((~np.isfinite(d0[new])).sum()),'newDepthQuantileMm':qtl(now[new]),'targetVertexLocalIDs':bv.tolist(),'targetVertexCombinedIDs':(bv+step).tolist()};rows.append(row);centers.extend((bv+step).tolist());step+=len(X);print({j:v for j,v in row.items()if 'IDs' not in j},flush=True)
(O/'scapula-targets0400.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'rows':rows,'seedCombinedIDs':centers,'releaseReady':False},indent=2))
