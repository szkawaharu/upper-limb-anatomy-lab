"""Source-near guidance and owner audit for original middle deltoid. Source
atlas distances are numerical proximity, not a medical insertion proof."""
from pathlib import Path
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
D=Path('work0330');R=Path('/tmp/stock-trap0330/reference');O=Path('work0600/results');S=.00555;k='v60DeltPost';X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3)
atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={v['id']:v for v in atlas['verified']};dist={}
for name,fn in [('scapula','FMA13395'),('humerus','FMA23130'),('clavicle','FMA13322')]:
 p=Path('/tmp/atlas0530')/(fn+'.stl');assert hashlib.sha256(p.read_bytes()).hexdigest()==ids[fn]['sha256'];sr=vtk.vtkSTLReader();sr.SetFileName(str(p));sr.Update();b=sr.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);z=np.array([di.EvaluateFunction(x)for x in X]);dist[name]=z
softA=np.flatnonzero((np.abs(dist['scapula'])<=3)&(w<.25));softB=np.flatnonzero((np.abs(dist['humerus'])<=3)&(w>.5));high=np.flatnonzero(w>.8)
out={'scope':__doc__,'vertices':len(X),'faces':len(f),'ownerA':int((w==0).sum()),'ownerB':int((w==1).sum()),'weightsQuantile':np.quantile(w,[0,.1,.25,.5,.75,.9,1]).tolist(),'nearA3mmWeightBelow025':softA.tolist(),'nearB3mmWeightAbove05':softB.tolist(),'highWeightAbove08':high.tolist(),'sourceDistanceMm':{k:v.tolist()for k,v in dist.items()},'releaseReady':False}
(O/'deltoid-post-anchors0600.json').write_text(json.dumps(out,separators=(',',':')));print('near A',len(softA),'near B',len(softB),'high',len(high),flush=True)
