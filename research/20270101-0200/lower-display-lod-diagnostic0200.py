"""Neutral display-only topology-preserving LOD experiment. The exact
closed raw material remains authoritative. Reject any lost true owner,
open edge, non-source vertex, or excess shape discrepancy; not adopted."""
from pathlib import Path
import numpy as np, vtk, json,hashlib,importlib.util
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
from scipy.spatial import cKDTree
G=Path('../grid0200');P=G/'lower-raw';R=G/'lower-raw-rig';k='v59TrapLower';H=lambda b:hashlib.sha256(b).hexdigest()
V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4');w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4')[parent];true=np.flatnonzero(w==0);assert len(true)==2055
pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(V,deep=True));cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0,(len(F)+1)*3,3,dtype=np.int64),deep=True),numpy_to_vtkIdTypeArray(F.ravel().astype(np.int64),deep=True));poly=vtk.vtkPolyData();poly.SetPoints(pts);poly.SetPolys(cells)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q=np.vstack([V,V[E].mean(1),V[F].mean(1)])
tree=cKDTree(V);rows=[]
for reduction in [.25,.419,.5,.65]:
 dec=vtk.vtkDecimatePro();dec.SetInputData(poly);dec.SetTargetReduction(reduction);dec.PreserveTopologyOn();dec.SplittingOff();dec.BoundaryVertexDeletionOff();dec.SetFeatureAngle(45);dec.Update();out=dec.GetOutput();A=vtk_to_numpy(out.GetPoints().GetData()).astype(float);B=vtk_to_numpy(out.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');err,idx=tree.query(A);srcExact=bool(np.all(err==0));retained=np.intersect1d(idx[err==0],true)
 e=B[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);s=np.sort(e,axis=1);_,ix,c=np.unique(s,axis=0,return_inverse=True,return_counts=True);balance=np.bincount(ix,weights=np.where(e[:,0]<e[:,1],1,-1));closed=bool(np.all(c==2)and np.all(balance==0))
 E2=np.unique(s,axis=0);Q2=np.vstack([A,A[E2].mean(1),A[B].mean(1)])
 if closed:
  with nd.Mesh(A,B)as m:d,_,_,fl,_=m.query(Q,threads=4)
  with nd.Mesh(V,F)as m:d2,_,_,fl2,_=m.query(Q2,threads=4)
  r0=dict(maxSourceToLodMm=float(abs(d).max()),p95SourceToLodMm=float(np.quantile(abs(d),.95)),maxLodToSourceMm=float(abs(d2).max()),p95LodToSourceMm=float(np.quantile(abs(d2),.95)),uncertain=int((fl!=0).sum()+(fl2!=0).sum()))
 else:r0={}
 row=dict(reduction=reduction,sourceFaces=len(F),resultFaces=len(B),resultVertices=len(A),allOutputVerticesOriginalSourceExact=srcExact,edgeIncidence2DirectedBalanced=closed,exactTrueOwnerVertices=len(true),retainedExactOwnerVertices=len(retained),lostExactOwnerVertices=len(true)-len(retained),actualSourceShapeSample=r0,releaseReady=False);rows.append(row);print(row,flush=True)
(G/'lower-display-lod-diagnostic0200.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
