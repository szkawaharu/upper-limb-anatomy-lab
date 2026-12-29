"""Original pinned source contact neighborhoods. Quantify overlap extent,
rest-derived side order and posed triangle projection deficit; no new pins."""
import numpy as np,json,gzip,hashlib
from pathlib import Path
from scipy.spatial import cKDTree
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
N=lambda a:np.linalg.norm(a,axis=-1);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
R=Path('research');D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').reshape(-1,3);idx=read('sourceIndex');pins=idx[read('pins')];u=json.load(open(R/'20261229-2330/native-source-supports2330.json'));labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];assert len(labels)==len(X)
S0=Path('/tmp/stock-native0700');r=json.load(open(S0/'receipt.json'));src=next(x for x in r['source']if x['id']=='v58Serratus')
def sr(k,dtype):
 f=src['files'][k];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Y=sr('rest','<f4').astype(float)/S;G=sr('faces','<u4');a=next(x for x in r['poses']if x['angle']==87)['files']['v58Serratus'];v=(S0/a['name']).read_bytes();assert H(v)==a['sha'];Q=np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/S
L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;assert H(np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
z=json.load(gzip.open(R/'20261230-0630/lat-serratus-endpoints0630.json.gz'));pairs=np.asarray(next(x for x in z['rows']if x['angle']==87)['newPairs'],int);assert len(pairs)==4532
fi=F[pairs[:,0]];gj=G[pairs[:,1]];a=X[fi];b=Y[gj];c=L[fi];d=Q[gj]
# Radial direction from torso centreline. For lateral/posterior surface
# diagnostic, estimate neutral chest centre using original rib bounds.
# Fixed centerline z from lower-thorax geometry source rest; compare multiple.
out={'scope':__doc__,'pairCount':len(pairs),'rows':[],'releaseReady':False}
def querypoly(v,f):
 poly=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts);cell=vtk.vtkCellArray();cell.SetCells(len(f),numpy_to_vtkIdTypeArray(np.c_[np.full(len(f),3),f].astype(np.int64).ravel(),deep=True));poly.SetPolys(cell);ed=vtk.vtkFeatureEdges();ed.SetInputData(poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();dist=vtk.vtkImplicitPolyDataDistance();dist.SetInput(poly);return dist,ed.GetOutput().GetNumberOfCells()
v0=np.unique(fi);v1=np.unique(gj);print('lat bounds',L[v0].min(0),L[v0].max(0),'serratus bounds',Q[v1].min(0),Q[v1].max(0))
for z0 in [-10,0,10,20,30,40,50,60]:
 mid=(a.mean(1)+b.mean(1))*.5;n=mid-np.array([0,0,z0]);n[:,1]=0;n/=np.maximum(N(n)[:,None],1e-20)
 # positive rest gap means lat lies farther outward than serratus
 pa=np.einsum('nvi,ni->nv',a,n);pb=np.einsum('nvi,ni->nv',b,n);gap=pa.min(1)-pb.max(1)
 pm=np.einsum('nvi,ni->nv',c,n);pn=np.einsum('nvi,ni->nv',d,n);deficit=pn.max(1)-pm.min(1)
 row={'centerZMm':z0,'restOutwardSeparated':int((gap>0).sum()),'restGapQuantiles':np.quantile(gap,[0,.1,.5,.9,1]).tolist(),'posedDeficitQuantiles':np.quantile(deficit,[0,.1,.5,.9,1]).tolist()};out['rows'].append(row);print(row,flush=True)
dist,bound=querypoly(Q,G);rest,rb=querypoly(Y,G);out['serratusBoundaryOrNonmanifoldEdges']=bound;out['restBoundaryOrNonmanifoldEdges']=rb
for sheet in [0,7,9]:
 ids=v0[labels[v0]==sheet];p=np.array([dist.EvaluateFunction(x)for x in L[ids]]);q=np.array([rest.EvaluateFunction(x)for x in X[ids]]);entry={'sheet':sheet,'vertices':len(ids),'posedSignedDistanceQuantiles':np.quantile(p,[0,.1,.5,.9,1]).tolist(),'restSignedDistanceQuantiles':np.quantile(q,[0,.1,.5,.9,1]).tolist(),'negativePose':int((p<0).sum()),'negativeRest':int((q<0).sum()),'poseBounds':[L[ids].min(0).tolist(),L[ids].max(0).tolist()]};out.setdefault('sheets',[]).append(entry);print(entry,flush=True)
(D/'lat-serratus-diagnostic0700.json').write_text(json.dumps(out,indent=2))
