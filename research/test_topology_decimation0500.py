"""Independent raw topology-preserving decimation candidates for posterior deltoid,
abdominal pectoralis and upper trapezius. No attachment remapping or publication."""
from pathlib import Path as P
import numpy as np, vtk,json,hashlib,time
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk,numpy_to_vtkIdTypeArray
src=P('recovery1229-0500/audit_raw_topology0500.py').read_text();exec(compile(src[:src.index('out=[]')],'raw topology helpers','exec'))
OUT=P('recovery1229-0500/topology-candidates');OUT.mkdir(exist_ok=True)
def poly(V,F):
 pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.asarray(V,dtype=np.float64),deep=True));cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p=vtk.vtkPolyData();p.SetPoints(pts);p.SetPolys(cells);return p
def extract(p):
 V=vtk_to_numpy(p.GetPoints().GetData()).astype(float);ca=vtk_to_numpy(p.GetPolys().GetData()).reshape(-1,4);assert np.all(ca[:,0]==3);return V,ca[:,1:].astype(int)
def quant(v):return [float(x)for x in np.quantile(v,[0,.5,.95,.99,1])]
def distance(V,p):
 loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();v=np.empty(len(V))
 for i,x in enumerate(V):
  cp=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);dist=vtk.reference(0.);loc.FindClosestPoint(x,cp,cell,sub,dist);v[i]=float(dist)**.5
 return quant(v)
def connected(V,F):
 from scipy.sparse import coo_matrix
 from scipy.sparse.csgraph import connected_components
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1)
 G=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();n,lb=connected_components(G,directed=False);cnt=np.bincount(lb);return {'components':int(n),'sizeLargest':sorted(cnt.tolist(),reverse=True)[:10]}
results=[]
for id in ['v60DeltPost','v60PecAbd','v59TrapUpper','v60DeltMid']:
 r=next(x for x in R['source'][0]['rows']if x['id']==id);b,tr=raw(AT/M[id]);U,I=np.unique(tr.reshape(-1,3),axis=0,return_inverse=True);F=I.reshape(-1,3);V=np.c_[-(U[:,0].astype(float)+14),1.70/scale+U[:,2].astype(float)-1341,U[:,1].astype(float)+72+.08/scale];orig=poly(V,F);X=read(r,'rest','<f4').reshape(-1,3).astype(float)/scale;G=read(r,'faces','<u4').reshape(-1,3).astype(int);runtime=poly(X,G)
 row={'id':id,'raw':{**topology(V,F),**connected(V,F)},'runtime':{**topology(X,G),**connected(X,G),'rawVerticesToRuntimeMm':distance(V,runtime),'runtimeVerticesToRawMm':distance(X,orig)},'variants':[]}
 target=1-len(G)/len(F)
 for q,feat in [(target,45.),(target,180.)]:
  dec=vtk.vtkDecimatePro();dec.SetInputData(orig);dec.SetTargetReduction(q);dec.PreserveTopologyOn();dec.SplittingOff();dec.BoundaryVertexDeletionOff();dec.SetFeatureAngle(feat);dec.Update();p=dec.GetOutput();A,B=extract(p);result={**topology(A,B),**connected(A,B),'targetReduction':q,'featureAngle':feat,'actualReduction':1-len(B)/len(F),'rawVerticesToCandidateMm':distance(V,p),'candidateVerticesToRawMm':distance(A,orig),'noNewBoundary':topology(A,B)['boundaryEdges']<=row['raw']['boundaryEdges'],'noNewNonmanifold':topology(A,B)['nonManifoldEdges']<=row['raw']['nonManifoldEdges']}
  row['variants'].append(result)
  if result['noNewBoundary'] and result['noNewNonmanifold']:
   f=OUT/f'{id}-feature{int(feat)}.npz';np.savez_compressed(f,positionsMm=A.astype('<f8'),faces=B.astype('<u4'));result['npzSha']=H(f.read_bytes());result['npzFile']=f.name
  print(id,feat,result,flush=True)
 results.append(row);(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':results,'complete':len(results)==4,'releaseReady':False},indent=2))
