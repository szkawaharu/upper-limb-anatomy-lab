"""Independent source-pinned point witness for the current measured
scapula/clavicle rig. Native signed depth and VTK signed distance
cross-check; no new owner, bone adjustment or clinical conclusion."""
from pathlib import Path
from fractions import Fraction
import numpy as np,json,hashlib,importlib.util
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('../grid1400');P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;k='v59TrapMiddle';i=1093
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
a=json.load(open(R/'receipt.json'));rig=next(q for q in a['poses']if q['angle']==60)['meta']['bones'];st=next(q for q in a['source']if q['id']==k);w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');raw=np.fromfile(P/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);x=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;assert w[p[i]]==1
def tx(k,v):
 q=rig[k];return Rotation.from_quat(q['q']).apply(v-np.array(q['rest'])/S)+np.array(q['p'])/S
def inv(k,v):
 q=rig[k];return Rotation.from_quat(q['q']).inv().apply(v-np.array(q['p'])/S)+np.array(q['rest'])/S
y=tx('scapula',x[i]);O=D/'middle-separate-a60-h16-1430-ray0.25-boneguard1430-part';q=json.load(open(O/'receipt.json'));v=np.fromfile(O/'middle-decoded.bin','<f8').reshape(-1,3);hi=np.fromfile(O/'middle-hi.bin','<f4').reshape(-1,3);assert H(v.tobytes())==q['decodedSHA']and np.array_equal(hi[i],(y*S).astype('<f4'));err=float(np.linalg.norm(v[i]/S-y))
r=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in r['verified']};rows=[]
for k0,fn in [('clavicle','FMA13322'),('scapula','FMA13395')]:
 path=Path('/tmp/atlas0530')/(fn+'.stl');assert H(path.read_bytes())==idx[fn]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();o=rd.GetOutput();V=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(V[:,0]+14),1.70/S+V[:,2]-1341,V[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));poly.SetPoints(pt);cell=vtk.vtkCellArray();cell.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));poly.SetPolys(cell);dist=vtk.vtkImplicitPolyDataDistance();dist.SetInput(poly)
 pts=np.array([x[i],inv(k0,y),inv(k0,v[i]/S)])
 with nd.Mesh(V,F)as mesh:
  d,f,bc,flag,wind=mesh.query(pts,threads=1);assert not(flag!=0).any();near=np.einsum('ij,ijk->ik',bc,V[F[f]])
 vv=np.array([dist.EvaluateFunction(p)for p in pts]);row={'bone':k0,'nativeSignedMm':d.tolist(),'vtkSignedMm':vv.tolist(),'absDistanceDifferenceMm':np.abs(np.abs(d)-np.abs(vv)).tolist(),'sourceReserveMm':float(max(-d[0],0)),'newAdditionalPenetrationMm':float(max(-d[1],0)-max(-d[0],0)),'decodedAdditionalPenetrationMm':float(max(-d[2],0)-max(-d[0],0)),'closestFaceIDs':f.tolist(),'nearestPointMm':near.tolist(),'nearestBarycentric':bc.tolist(),'nativeWinding':wind.tolist()};rows.append(row);print(row,flush=True)
p0={'scope':__doc__,'rawVertexID':i,'coarseGroup':int(p[i]),'coarseWeight':float(w[p[i]]),'rawAtlasCoordinate':raw[i].tolist(),'sourceMm':x[i].tolist(),'actualOwnerTargetMm':y.tolist(),'decodedErrorMm':err,'rows':rows,'releaseReady':False}
(D/'middle-owner-bone-witness1430.json').write_text(json.dumps(p0,indent=2))
