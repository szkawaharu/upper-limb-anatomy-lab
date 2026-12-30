"""Original deltoid owner provenance: coarse field weights and raw mapped
source vertices vs original true source bone distance. No owner changes."""
from pathlib import Path
import json,numpy as np,vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
S=.00555;P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results');L=O/'lift';A=O/'raw';B=Path('work0700/results/shoulder-rig-bones')
specs={x['id']:x for x in json.load(open(A/'receipt.json'))['rows']};audit={x['muscle']:x for x in json.load(open(O/'pinned-bone0830.json'))['rows']};bones={}
for k in ['clavicle','scapula','humerus']:
 X=np.fromfile(B/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(B/f'{k}-faces.u32','<u4').reshape(-1,3);p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));p.SetPoints(pt);cl=vtk.vtkCellArray();cl.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(cl);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);bones[k]=di
out=[]
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 X=np.fromfile(A/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;C=np.fromfile(A/f'{k}-coarse64.bin','<f8').reshape(-1,3)/S;parent=np.fromfile(A/f'{k}-parent.bin','<u4');w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');rows=[]
 for val,owner in [(0,specs[k]['a']),(1,specs[k]['b'])]:
  ids=np.flatnonzero(w[parent]==val);cids=np.flatnonzero(w==val)
  def measure(X,ids):
   d=np.array([bones[owner].EvaluateFunction(x)for x in X[ids]])
   return {'count':len(ids),'signedMmMin':float(d.min(initial=0)),'signedMmMax':float(d.max(initial=0)),'absDistanceQuantilesMm':np.quantile(abs(d),[0,.25,.5,.75,.9,1]).tolist()if len(d)else [],'absMore0p5':int((abs(d)>.5).sum()),'absMore2':int((abs(d)>2).sum()),'absMore5':int((abs(d)>5).sum()),'absMore10':int((abs(d)>10).sum()),'insideMore0p1':int((d<-.1).sum())}
  row={'owner':owner,'raw':measure(X,ids),'coarse':measure(C,cids),'adverseOtherOwners':[]}
  for p in audit[k]['rows']:
   v=np.intersect1d(ids,np.asarray(p['ids'],dtype=np.int64));groups=np.unique(parent[v])
   if len(v):row['adverseOtherOwners'].append({'otherBone':p['bone'],'rawCount':len(v),'coarseGroupCount':len(groups),'rawOwnerDistance':measure(X,v),'coarseOwnerDistance':measure(C,groups),'maxPosedOtherBoneDepthMm':p['pinnedMaxDepthMm']})
  rows.append(row);print(k,owner,json.dumps(row),flush=True)
 out.append({'muscle':k,'rows':rows})
(O/'owner-provenance0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
