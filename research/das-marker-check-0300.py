import json,numpy as np,vtk,hashlib
from pathlib import Path as P
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
W=P('recovery1229-0300');D=W/'das-reference';A=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
j=json.loads((W/'das-source-comparison.json').read_text());b=json.load(open('recovery1228-2330/fresh-bones.json'))['0'];rows=[];M={}
for k,r in j['bones'].items():
 x=vtk.vtkXMLPolyDataReader();x.SetFileName(str(D/r['sourceGeometry']));x.Update();p=vtk.vtkPolyData();p.DeepCopy(x.GetOutput());v=vtk_to_numpy(p.GetPoints().GetData()).astype(float)*1000;pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));p.SetPoints(pts);dd=vtk.vtkImplicitPolyDataDistance();dd.SetInput(p)
 y=vtk.vtkSTLReader();y.SetFileName(str(A/r['targetGeometry']));y.Update();q=vtk.vtkPolyData();q.DeepCopy(y.GetOutput());a=vtk_to_numpy(q.GetPoints().GetData()).astype(float);v2=np.c_[-(a[:,0]+14),1.70/s+a[:,2]-1341,a[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v2,deep=True));q.SetPoints(pts);ee=vtk.vtkImplicitPolyDataDistance();ee.SetInput(q);M[k]=(dd,ee)
for m in json.loads((D/'markers.json').read_text()):
 k=m['frame'].split('/')[-1].replace('_r','');r=j['bones'][k];loc=np.array(m['location'])*1000;q=r['scale']*loc@np.array(r['rotationRowConvention'])+np.array(r['translationMm']);d,e=M[k];row={**m,'mappedMm':q.tolist(),'referenceSignedDistanceMm':d.EvaluateFunction(loc),'targetSignedDistanceMm':e.EvaluateFunction(q)}
 if m['name'] in ['SC','GH','AC']:
  rig=np.array(b[k]['rest'])/s;row['existingNeutralRigCenterMm']=rig.tolist();row['distanceToRigCenterMm']=float(np.linalg.norm(q-rig));row['caution']='Marker vs rig center, not necessarily the same anatomical definition.'
 rows.append(row);print(row,flush=True)
ep=[]
for r in j['mappedEndpoints']:
 d,e=M[r['bone']];ep.append({'bundle':r['bundle'],'endpoint':r['endpoint'],'bone':r['bone'],'referenceSignedDistanceMm':d.EvaluateFunction(r['referenceMm']),'targetSignedDistanceMm':e.EvaluateFunction(r['mappedMm'])})
out={'scope':'Independent named DAS markers and sample deltoid endpoints mapped to current bones; exact nearest triangle distance (signed VTK diagnostic). Marker/rig-center definitions can differ; some markers are external, orientation and anatomy not certified.','markers':rows,'endpoints':ep,'sourceFixedPinsChanged':0,'releaseReady':False}
(W/'das-marker-check.json').write_text(json.dumps(out,indent=2))
