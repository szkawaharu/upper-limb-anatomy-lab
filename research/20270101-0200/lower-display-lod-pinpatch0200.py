"""Neutral display-only LOD of free surface patch; every original face
incident to an inherited exact pin is immutable, and free-patch
boundary vertices cannot be deleted. Validate source IDs and full
stitched topology. No claim of dynamic, anatomical, or release pass."""
from pathlib import Path
import numpy as np,vtk,json,hashlib,importlib.util
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
G=Path('../grid0200');P=G/'lower-raw';R=G/'lower-raw-rig';k='v59TrapLower';H=lambda b:hashlib.sha256(b).hexdigest()
V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4');w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4')[parent];true=np.flatnonzero(w==0);assert len(true)==2055
frozen=np.isin(F,true).any(1);fixedFaces=F[frozen];free=F[~frozen];freeIds=np.unique(free);FF=np.searchsorted(freeIds,free);X=V[freeIds]
pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(X,deep=True));cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0,(len(FF)+1)*3,3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(FF.ravel().astype(np.int64),deep=True));poly=vtk.vtkPolyData();poly.SetPoints(pts);poly.SetPolys(cells)
sourceids=numpy_to_vtkIdTypeArray(freeIds.astype(np.int64),deep=True);sourceids.SetName('source_id');poly.GetPointData().AddArray(sourceids)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def edges(F):
 e=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);s=np.sort(e,axis=1);E,ix,c=np.unique(s,axis=0,return_inverse=True,return_counts=True);balance=np.bincount(ix,weights=np.where(e[:,0]<e[:,1],1,-1));return E,c,balance
E,c,b=edges(F);assert np.all(c==2)&np.all(b==0);Q=np.vstack([V,V[E].mean(1),V[F].mean(1)]);EF,cf,_=edges(free);oldBoundary=EF[cf==1];rows=[]
for reduction in [.25,.45,.6]:
 dec=vtk.vtkDecimatePro();dec.SetInputData(poly);dec.SetTargetReduction(reduction);dec.PreserveTopologyOn();dec.SplittingOff();dec.BoundaryVertexDeletionOff();dec.SetFeatureAngle(45);dec.Update();o=dec.GetOutput();av=vtk_to_numpy(o.GetPoints().GetData()).astype(float);B=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:];sid=o.GetPointData().GetArray('source_id');assert sid is not None;ids=vtk_to_numpy(sid).astype(np.int64);assert np.array_equal(V[ids],av)and len(np.unique(ids))==len(ids)
 newFree=ids[B].astype('<u4');EE,cc,bb=edges(newFree);exactBoundary=np.array_equal(EE[cc==1],oldBoundary);combined=np.vstack([fixedFaces,newFree]);I=np.unique(combined);A=V[I];B=np.searchsorted(I,combined).astype('<u4');E2,c2,b2=edges(B);closed=bool(np.all(c2==2)and np.all(b2==0));retained=np.isin(true,I);assert retained.all()
 Q2=np.vstack([A,A[E2].mean(1),A[B].mean(1)])
 if closed:
  with nd.Mesh(A,B)as m:d,_,_,fl,_=m.query(Q,threads=4)
  with nd.Mesh(V,F)as m:d2,_,_,fl2,_=m.query(Q2,threads=4)
  r0=dict(maxSourceToLodMm=float(abs(d).max()),p95SourceToLodMm=float(np.quantile(abs(d),.95)),maxLodToSourceMm=float(abs(d2).max()),p95LodToSourceMm=float(np.quantile(abs(d2),.95)),uncertain=int((fl!=0).sum()+(fl2!=0).sum()))
 else:r0={}
 row=dict(reductionFree=reduction,sourceFaces=len(F),frozenFaces=len(fixedFaces),resultFaces=len(B),resultVertices=len(A),unchangedPinIncidentFaces=int(frozen.sum()),allOutputVerticesOriginalSourceExact=True,freeBoundaryEdgeIdentityExact=exactBoundary,edgeIncidence2DirectedBalanced=closed,exactTrueOwnerVertices=len(true),retainedExactOwnerVertices=int(retained.sum()),actualSourceShapeSample=r0,releaseReady=False);rows.append(row);print(row,flush=True)
 np.savez_compressed(G/f'lower-display-lod-pinpatch-{reduction:g}0200.npz',sourceVertexIds=I,faces=B)
(G/'lower-display-lod-pinpatch0200.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
