"""Diagnose whether the straight source chords of exact ambient-map
counterexamples pass through muscle tissue. Discrete closed-source inside
queries and nearest surface depths cannot certify an entire intrinsic path.
An independently outside interior point shows that straight chord is not
wholly inside the source volume; no clinical assertion."""
from pathlib import Path
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(np.int64)
def poly(v,f=None):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts)
 if f is not None:
  ca=vtk.vtkCellArray();ca.SetCells(len(f),numpy_to_vtkIdTypeArray(np.c_[np.full(len(f),3),f].ravel(),deep=True));p.SetPolys(ca)
 return p
p=poly(X,F);closed=bool(vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(p));loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p)
w=Path('research/20261231-0930/high-angle-owner-witness0930.json');q=json.load(open(w));rows=[]
if closed:
 for r in q['rows']:
  a,b=X[r['ids']];t=np.arange(1,2000)/2000;z=(1-t[:,None])*a+t[:,None]*b
  e=vtk.vtkSelectEnclosedPoints();e.SetInputData(poly(z));e.SetSurfaceData(p);e.SetTolerance(1e-10);e.CheckSurfaceOn();e.Update();inside=vtk_to_numpy(e.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool);signed=np.asarray([di.EvaluateFunction(x)for x in z]);outside=(~inside)&(signed>1e-6)
  v={'ids':r['ids'],'modeApplicability':r['modeApplicability'],'samples':len(t),'outsideBoth':int(outside.sum()),'insideCount':int(inside.sum()),'maxConfirmedOutsideDepthMm':float(signed[outside].max(initial=0))}
  if outside.any():
   i=int(np.argmax(np.where(outside,signed,0.)));c=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d=vtk.reference(0.);loc.FindClosestPoint(z[i],c,cell,sub,d);v.update(t=float(t[i]),outsidePointMm=z[i].tolist(),nearestSurfaceMm=c,nearestDistanceMm=float(d)**.5,bothMethodsAgree=bool(abs(float(d)**.5-signed[i])<1e-7));assert v['bothMethodsAgree']
  rows.append(v);print(v)
Path('research/20261231-0930/high-angle-chord0930.json').write_text(json.dumps({'scope':__doc__,'sourceClosedAsRead':closed,'sourceSHA':M['files']['sourceFloat32']['sha256'],'facesSHA':M['files']['faces']['sha256'],'witnessSHA':H(w.read_bytes()),'rows':rows,'releaseReady':False},indent=2))
print('source closed',closed)
