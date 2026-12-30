"""Source SC paired surface geometry; no original joint-center mutation."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
from pathlib import Path
import numpy as np,json,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);P=O/'coupled-torso';sc=np.array(z.rows[0]['clavicle']['rest'])/z.S-z.ac
def part(k):
 if k=='clavicle':return z.part(k)
 X=np.fromfile(P/f'{k}.f32','<f4').reshape(-1,3).astype(float)/z.S-z.ac;F=np.fromfile(P/f'{k}.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
 b=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));b.SetPoints(pt);cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));b.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);return X,F,E,b,di
ds={k:part(k)for k in ['clavicle','manubrium','R1']};out=[]
for k,l in [('clavicle','manubrium'),('manubrium','clavicle'),('clavicle','R1'),('R1','clavicle')]:
 X,F,E,b,di=ds[k];x=X[N(X-sc)<25];dj=ds[l][-1];d=z.dist(dj,x);print(k,l,'near',len(x),'min',float(d.min()),'max',float(d.max()),flush=True)
 m=(d<5)&(d>-.5);p=x[m];other=[];normals=[]
 for v in p:
  q=[0.,0.,0.];dj.EvaluateFunctionAndGetClosestPoint(v,q);g=[0.,0.,0.];dj.EvaluateGradient(v,g);other.append(q);normals.append(g)
 if not len(p):continue
 other=np.asarray(other);m=(p+other)/2
 if len(p):
  zz=m-m.mean(0);_,s,V=np.linalg.svd(zz,full_matrices=False);out.append({'pair':[k,l],'n':len(p),'distanceRange':[float(d[(d<5)&(d>-.5)].min()),float(d[(d<5)&(d>-.5)].max())],'midpointCentroidRelativeSC':(m.mean(0)-sc).tolist(),'planeAxes':V.tolist(),'spreadMm':(s/np.sqrt(len(p))).tolist()})
  np.savez_compressed(O/f'sc-patch-{k}-{l}.npz',source=p-sc,other=other-sc,midpoint=m-sc,normal=normals)
(O/'sc-patch0730.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
