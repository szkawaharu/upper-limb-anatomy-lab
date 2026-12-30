"""Independent affected source vertices/edge midpoints/face centroids against
all82 source bones; stock-relative signed-depth guard, not continuous contact."""
from pathlib import Path
import numpy as np,json,re,vtk,sys
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
S=.00555;D=Path('work0330');O=Path('work0830/results');L=O/'lift';A=O/'raw';B=Path('work0700/results/shoulder-rig-bones');T=Path('work0800/results/gh-torso');k='v60DeltMid';tag=sys.argv[1];X=np.fromfile(A/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;Q0=np.fromfile(L/f'{k}-groupLift.f32','<f4').reshape(-1,3);Y0=np.fromfile(O/'guard-final'/f'{tag}.f32','<f4').reshape(-1,3);Q=Q0.astype(float)/S;Y=Y0.astype(float)/S;F=np.fromfile(L/f'{k}-faces.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);changed=np.any(Q0!=Y0,1);ids=np.flatnonzero(changed);EE=E[changed[E].any(1)];FF=F[changed[F].any(1)];N=lambda x:np.linalg.norm(x,axis=-1)
def sample(V):return np.concatenate([V[ids],V[EE].mean(1),V[FF].mean(1)])
x,q,y=map(sample,[X,Q,Y]);bones=json.load(open(O/'composite-input0830.json'))['rows'][0]['bones'];man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',(D/'repo/index.html').read_text()).group(1));identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};sources={k:(B/f'{k}-rest.f32',B/f'{k}-faces.u32',b)for k,b in bones.items()};sources.update({z['id']:(T/f"{z['id']}.f32",T/f"{z['id']}.u32",identity)for z in man});assert len(sources)==82;rows=[]
for k,(v,f,b) in sources.items():
 V=np.fromfile(v,'<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(f,'<u4').reshape(-1,3);lo=V.min(0);hi=V.max(0);rot=R.from_quat(b['q']);p=np.array(b['p'])/S;r=np.array(b['rest'])/S;u=rot.inv().apply(q-p)+r;w=rot.inv().apply(y-p)+r;pad=N(y-q).max(initial=0)+.2;m=((u>=lo-pad)&(u<=hi+pad)).all(1)|((w>=lo-pad)&(w<=hi+pad)).all(1)
 if not m.any():continue
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));poly.SetPolys(cells)
 if not vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly):rows.append({'bone':k,'closed':False,'samples':int(m.sum())});continue
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);src=np.array([di.EvaluateFunction(z)for z in x[m]]);a=np.array([di.EvaluateFunction(z)for z in u[m]]);b0=np.array([di.EvaluateFunction(z)for z in w[m]]);lim=np.minimum(np.maximum(src,-.1)-.1,a);bad=b0-lim<-1e-6;absBad=(b0<-np.maximum(-src,0)-.1);oldbad=(a<-np.maximum(-src,0)-.1);row={'bone':k,'closed':True,'samples':int(m.sum()),'newWorseGuardCount':int(bad.sum()),'newAbsoluteBadCount':int((absBad&~oldbad).sum()),'minGuardMm':float((b0-lim).min(initial=0)),'baselineAbsoluteBad':int(oldbad.sum()),'candidateAbsoluteBad':int(absBad.sum())};rows.append(row);print(row,flush=True)
(O/'guard-final'/f'{tag}-bone-delta0830.json').write_text(json.dumps({'scope':__doc__,'changedVertices':len(ids),'samples':len(q),'sourceBones':82,'rows':rows,'releaseReady':False},indent=2))
