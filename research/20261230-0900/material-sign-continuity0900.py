"""Source-relative signed-distance penetration diagnostic on native closed
surfaces. Original pair identity checks remain independently required.
This quantifies actual depth/area rather than interpreting triangle-pair
counts as medical injury, clinical truth, or a release gate."""
from pathlib import Path
import numpy as np,json,hashlib,sys,vtk,time
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('research');D=Path('../../work0800/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];raw=orig.copy();z=np.load(D/'localarap-risk-revert-40800.npz');raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,Y];ff=np.r_[F,G+nlat];labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];lab=np.r_[labels,np.full(len(B),10)];parts={k:ff[(lab[ff]==k).all(1)]for k in [0,7,8,9,10]}
def mk(v,f):
 I=np.unique(f);mp=np.full(len(v),-1,int);mp[I]=np.arange(len(I));p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v[I]),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(mp[f],dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);ed=vtk.vtkFeatureEdges();ed.SetInputData(p);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0
 t=v[f]-v[I].mean(0);vol=float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6);fn=vtk.vtkImplicitPolyDataDistance();fn.SetInput(p);return fn,closed,vol
def sdist(fn,pts):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));fn.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()

# A fixed query cannot change true inside/outside without a surface crossing.
# The triangle linear path is contained within the maximum vertex displacement.
# Compare pseudo-normal signed distance to that exact conservative bound.
name='repaired-material-admm-7-free-5e-05-0-1280900.npz';q=np.load(OUT/name);v0=orig.copy();v0[q['index']]=q['position'];v=v0.astype(float)/S;moved=(lab==7);disp=float(N(v[moved]-cur[moved]).max());f=parts[7];before,c,vol=mk(cur,f);after,ca,vo=mk(v,f);assert c and ca
rows=[]
for a in [10,0,8,9]:
 i=np.unique(parts[a]);assert np.array_equal(v[i],cur[i]);d0=sdist(before,cur[i]);d1=sdist(after,v[i]);flip=(np.sign(d0)!=np.sign(d1));noCross=flip&(np.abs(d0)>disp+1e-5);unsignedChange=np.abs(np.abs(d1)-np.abs(d0));p=np.flatnonzero(noCross);row={'queryPart':a,'queryVertices':len(i),'movingSurfaceMaxDisplacementMm':disp,'signFlips':int(flip.sum()),'signFlipsPriorDistanceBeyondWholePathBound':int(noCross.sum()),'unsignedDistanceChangeOverBound':int((unsignedChange>disp+1e-5).sum()),'maxUnsignedChangeMm':float(unsignedChange.max()),'maxPseudoSignedChangeMm':float(np.abs(d1-d0).max()),'examples':[{'sourceVertex':int(i[j]),'priorMm':float(d0[j]),'candidateMm':float(d1[j])}for j in p[np.argsort(-np.abs(d1[p]-d0[p]))[:10]]]};rows.append(row);print(row,flush=True)
(OUT/'material-sign-continuity0900.json').write_text(json.dumps({'scope':'Exact vertex-motion Hausdorff upper bound, fixed query points. Nearest pseudo-normal sign flips beyond any possible linear-path crossing are numerical/semantic ambiguity, not medical penetration. Exact triangle tests remain necessary.','candidateSHA':H((OUT/name).read_bytes()),'rows':rows,'releaseReady':False},indent=2))
