"""Symmetric dynamically rebuilt closed-material signed-point depth.
Same exact source split topology for each pose, original raw query vertices.
Conservative original source reserves are not anatomical clearance.
Nearest-cell barycentric subgradient only where adverse; independent
enclosed-point and nearest-cell check is separate from optimization.
No reassignment of LAT true pins or serratus existing static proxy."""
import time, numpy as np, vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
def surf(V,F):
 p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(np.ascontiguousarray(V),deep=True));p.SetPoints(pt)
 ca=vtk.vtkCellArray();ca.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(ca)
 # Closure is established independently once for same immutable F.
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p)
 return p,di,V.min(0),V.max(0)
def signed(S,X):
 p,di,lo,hi=S;sel=np.flatnonzero(np.all((X>=lo-1)&(X<=hi+1),axis=1));d=np.full(len(X),1e6);a=vtk.vtkDoubleArray();a.SetNumberOfTuples(len(sel));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(X[sel]),deep=False),a);d[sel]=vtk_to_numpy(a)
 return d,sel
def check(S,X,d,sel):
 p,di,_,_=S;ids=sel[np.abs(d[sel])>.1];ids=np.unique(np.r_[ids[::max(1,len(ids)//300)],sel[np.argsort(d[sel])[:50]]]);ids=ids[np.abs(d[ids])>.1]
 points=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(np.ascontiguousarray(X[ids]),deep=True));points.SetPoints(pt);enc=vtk.vtkSelectEnclosedPoints();enc.SetInputData(points);enc.SetSurfaceData(p);enc.SetTolerance(1e-8);enc.Update();inside=vtk_to_numpy(enc.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool)
 loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();err=[]
 for j in ids:
  z=[0.,0.,0.];c=vtk.reference(0);s=vtk.reference(0);v=vtk.reference(0.);loc.FindClosestPoint(X[j],z,c,s,v);err.append(abs(float(v)**.5-abs(d[j])))
 return {'sampleCount':len(ids),'signDisagreements':int((inside!=(d[ids]<0)).sum()),'maxDistanceDisagreementMm':max(err,default=0),'allQueried':len(sel)}
def describe(d0,d1,tol=.1):
 b=np.maximum(-d0,0);x=np.maximum(-d1,0)-b;q=np.maximum(x-tol,0)
 return {'adverse':int((x>tol).sum()),'maxAddedDepthMm':float(x.max(initial=0)),'severitySquared':float(q@q),'sourceInside':int((d0<-.1).sum())}
def nearest_gradient(S,V,F,X,d,dep,weight):
 # Signed d at a nonzero adverse point moves along outward nearest direction.
 # Validate the nearest-cell witness against independently queried |d|.
 p,di,_,_=S;loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();ids=np.flatnonzero(dep>1e-9);g=np.zeros_like(X);h=np.zeros_like(V);bad=0
 for i in ids:
  z=[0.,0.,0.];c=vtk.reference(0);s=vtk.reference(0);v=vtk.reference(0.);loc.FindClosestPoint(X[i],z,c,s,v)
  dist=float(v)**.5
  if abs(dist-abs(d[i]))>1e-7 or dist<1e-9:bad+=1;continue
  fi=F[int(c)];a,b,e=V[fi];u=b-a;w=e-a;z=np.asarray(z);r=z-a;uu=u@u;uw=u@w;ww=w@w;den=uu*ww-uw*uw
  if den<=0:bad+=1;continue
  l=(ww*(u@r)-uw*(w@r))/den;m=(uu*(w@r)-uw*(u@r))/den;bc=np.array([1-l-m,l,m])
  if np.max(np.abs(bc@V[fi]-z))>1e-7 or bc.min()<-1e-6:bad+=1;continue
  direction=(X[i]-z)/dist*np.sign(d[i]);q=-2*weight[i]*dep[i]*direction;g[i]+=q
  np.add.at(h,fi,-bc[:,None]*q[None,:])
 return g,h,{'active':len(ids),'unresolved':bad}
if __name__=='__main__':
 from pathlib import Path
 import json,sys,hashlib
 O=Path('../grid1300');L=Path('../grid1200');mode=sys.argv[1];t=time.time();N=[len(np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4'))//3,len(np.fromfile(O/'serratus/canonicalSourceMm.bin','<f8'))//3]
 roots=[L,O];k=[f'commoncoarsecover-{mode}-h12-p000-w5','serratus-canonical-chart-h12'];J=[f'joint-native-serratus-{mode}-h12-lat',f'joint-native-serratus-{mode}-h12-serratus'];names=[mode,'serratus'];X=[];F=[];Y=[];Z=[]
 for i in range(2):
  P=roots[i]/(k[i]+'-part');Q=roots[i]/(J[i]+'-part');name=names[i];X.append(np.fromfile(P/f'{name}-source-mm.bin','<f8').reshape(-1,3));F.append(np.fromfile(P/f'{name}-faces.bin','<u4').reshape(-1,3));Y.append(np.fromfile(P/f'{name}-decoded.bin','<f8').reshape(-1,3)/.00555);Z.append(np.fromfile(Q/f'{name}-decoded.bin','<f8').reshape(-1,3)/.00555)
 rows=[]
 for i in range(2):
  j=1-i;s=surf(X[j],F[j]);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(s[0]);x=X[i][:N[i]];d0,sel=signed(s,x);c0=check(s,x,d0,sel);S=surf(Y[j],F[j]);d1,sel=signed(S,Y[i][:N[i]]);c1=check(S,Y[i][:N[i]],d1,sel);T=surf(Z[j],F[j]);d2,sel=signed(T,Z[i][:N[i]]);c2=check(T,Z[i][:N[i]],d2,sel);q={'query':names[i],'target':names[j],'source':c0,'baseline':describe(d0,d1),'joint':describe(d0,d2),'baselineSign':c1,'jointSign':c2,'newAdverse':int(((np.maximum(-d2,0)-np.maximum(-d0,0)>.1)&(np.maximum(-d1,0)-np.maximum(-d0,0)<=.1)).sum())};rows.append(q);print(q,flush=True)
 print('seconds',time.time()-t,flush=True);Path(f'../grid1330/symmetric-{mode}-depth.json').write_text(json.dumps({'scope':__doc__,'mode':mode,'rows':rows,'seconds':time.time()-t,'releaseReady':False},indent=2))
