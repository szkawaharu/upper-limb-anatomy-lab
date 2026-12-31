"""Independent numerical positive-depth point diagnostic against CLOSED
raw serratus source and actual split charts. Signed nearest distance
checked against separate enclosed-point + nearest-cell search on
deterministic nonboundary sample and adverse witnesses. The raw guide
stock baseline is not used as a signed volume (may self-intersect).
Point depth is not triangle clearance or medical volume."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
P=Path('../grid1300/serratus');L=Path('../grid1200');O=Path('../grid1300');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(P/'canonical-source-receipt.json'));SX=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);assert H(SX.tobytes())==sr['canonicalSourceMmSHA'];SF=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);X=np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4').reshape(-1,3).astype(float)/S
def poly(X,F=None):
 p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));p.SetPoints(pt)
 if F is not None:
  c=vtk.vtkCellArray();c.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(c)
 return p
def surface(X,F):
 p=poly(X,F);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(p);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();return p,di,loc,X.min(0),X.max(0)
def depth(surface,V):
 p,di,loc,lo,hi=surface;sel=np.flatnonzero(np.all((V>=lo-2)&(V<=hi+2),axis=1));d=np.full(len(V),1e9);a=vtk.vtkDoubleArray();a.SetNumberOfTuples(len(sel));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(V[sel]),deep=False),a);d[sel]=vtk_to_numpy(a)
 # independent sampled sign and distance on deterministic evenly spaced
 # near surface and highest penetration points; no ambiguous near-zero claim.
 si=sel[np.abs(d[sel])>.1];i=np.unique(np.r_[si[::max(1,len(si)//300)],sel[np.argsort(d[sel])[:50]]]);i=i[np.abs(d[i])>.1]
 enc=vtk.vtkSelectEnclosedPoints();enc.SetInputData(poly(V[i]));enc.SetSurfaceData(p);enc.SetTolerance(1e-8);enc.Update();inside=vtk_to_numpy(enc.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool);wrong=int((inside!=(d[i]<0)).sum());err=[]
 for j in i:
  z=[0.,0.,0.];c=vtk.reference(0);s=vtk.reference(0);v=vtk.reference(0.);loc.FindClosestPoint(V[j],z,c,s,v);err.append(abs(float(v)**.5-abs(d[j])))
 return d,{'pointSamples':len(i),'signDisagreements':wrong,'maxDistanceDisagreementMm':max(err,default=0),'queriedPoints':len(sel)}
def load(root,k,name,n=None):
 p=root/(k+'-part');q=json.load(open(p/'receipt.json'));f=np.fromfile(p/f'{name}-faces.bin','<u4').reshape(-1,3);y=np.fromfile(p/f'{name}-decoded.bin','<f8').reshape(-1,3);assert H(y.tobytes())==q['decodedSHA'] and H(f.tobytes())==q['facesSHA'];return (y[:n]/S if n else y/S),f
src=surface(SX,SF);d0,check=depth(src,X);Y,F=load(O,'serratus-canonical-chart-h12','serratus');surf=surface(Y,F);rows=[]
for m in ['fixed','slide']:
 A,_=load(L,f'commoncoarsecover-{m}-h12-p000-w5',m,len(X));B,_=load(L,f'joint-native-serratus-{m}-h12-lat',m,len(X));T,TF=load(O,f'joint-native-serratus-{m}-h12-serratus','serratus');b=surface(T,TF)
 d1,c1=depth(surf,A);d2,c2=depth(b,B);base=np.maximum(-d0,0);x=np.maximum(-d1,0)-base;y=np.maximum(-d2,0)-base;old=x>.1;new=y>.1
 rows.append({'mode':m,'sourceInsideOver0.1Mm':int((d0<-.1).sum()),'initialAdverse':int(old.sum()),'jointAdverse':int(new.sum()),'newlyAdverse':int((new&~old).sum()),'cleared':int((old&~new).sum()),'initialMaxAdditionalDepthMm':float(x.max(initial=0)),'jointMaxAdditionalDepthMm':float(y.max(initial=0)),'initialSeveritySquared':float(np.sum(np.maximum(x-.1,0)**2)),'jointSeveritySquared':float(np.sum(np.maximum(y-.1,0)**2)),'initialSignCheck':c1,'jointSignCheck':c2})
 print(rows[-1],flush=True)
out={'scope':__doc__,'sourceSignCheck':check,'rows':rows,'releaseReady':False};(O/'serratus-volume-depth1300.json').write_text(json.dumps(out,indent=2))
