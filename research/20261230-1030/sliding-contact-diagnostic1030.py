from pathlib import Path
import numpy as np,json,hashlib,sys,re,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');AT=Path('/tmp/atlas0530');s=S
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
rig=json.load(open('../results/rig-stock86-87.json'))['87']; ident={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
b=Bone('FMA13395.stl',rig['scapula']);ed=vtk.vtkFeatureEdges();ed.SetInputData(b.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0
def sd(b,v,pose=True):
 q=b.back(v)if pose else v;u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
q=np.load(OUT/'sliding-combined-first1000.npz');z=orig.copy();z[q['index']]=q['position'];vv=z.astype(float)/S
ids=ambiguous
vs=[('neutral',rest,False),('fixed',cur,True),('unconstrained',vv,True),('stockTarget',target,True)]
rows=[]
for k,v,p in vs:
 ds=sd(b,v[ids],p);row={'model':k,'signedDistanceMm':ds.tolist(),'min':float(ds.min()),'max':float(ds.max()),'inside':int((ds<0).sum()),'deepOver0.1':int((ds<-.1).sum())};print(k,row['min'],row['max'],row['inside'],flush=True);rows.append(row)
print('baseline vs candidate all vertices')
for part in [7,8]:
 I=np.flatnonzero(labs==part);a=sd(b,cur[I]);c=sd(b,vv[I]);d=np.maximum(-c,0)-np.maximum(-a,0); print(part,'n',len(I),'worse',int((d>.1).sum()),'max',float(d.max()),'old inside',int((a<0).sum()),'new inside',int((c<0).sum()),flush=True)
 row={'part':part,'oldInside':int((a<0).sum()),'newInside':int((c<0).sum()),'worse':int((d>.1).sum()),'maxAdditionalMm':float(d.max())};rows.append(row)
(OUT/'sliding-contact-diagnostic1030.json').write_text(json.dumps({'rows':rows,'scope':'Exact atlas scapula signed vertex distance only; not full triangle or continuous proof.'},indent=2))
