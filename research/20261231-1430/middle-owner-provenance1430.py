"""Source geometry provenance of the existing model's scapula-weight
1 region of middle trapezius. Proximity does not prove attachment and
does not authorize reassigning it."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;k='v59TrapMiddle'
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd);r=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in r['verified']}
w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;C=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;groups={'raw':(np.flatnonzero(w[p]==1),X[w[p]==1]),'coarseVirtual':(np.flatnonzero(w==1),C[w==1])}
out={}
for name,fn in [('clavicle','FMA13322'),('scapula','FMA13395')]:
 path=Path('/tmp/atlas0530')/(fn+'.stl');assert H(path.read_bytes())==idx[fn]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();o=rd.GetOutput();V=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(V[:,0]+14),1.70/S+V[:,2]-1341,V[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 with nd.Mesh(V,F)as mesh:
  out[name]={}
  for k0,(_,pts)in groups.items():
   d,f,bc,flag,wind=mesh.query(pts,threads=2);assert not(flag!=0).any();out[name][k0]=d
rows=[]
for k0,(ids,pts)in groups.items():
 c=out['clavicle'][k0];s=out['scapula'][k0];near=abs(c)<abs(s)
 row={'kind':k0,'count':len(pts),'insideClavicleMore0p1':int((c<-.1).sum()),'insideScapulaMore0p1':int((s<-.1).sum()),'closerToClavicleSurface':int(near.sum()),'clavicleWithin2Mm':int((abs(c)<2).sum()),'scapulaWithin2Mm':int((abs(s)<2).sum()),'clavicleSignedQuantilesMm':np.quantile(c,[0,.1,.25,.5,.75,.9,1]).tolist(),'scapulaSignedQuantilesMm':np.quantile(s,[0,.1,.25,.5,.75,.9,1]).tolist(),'rawCloserClavicleIds':ids[near].tolist()};rows.append(row);print(row,flush=True)
(D/'middle-owner-provenance1430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
