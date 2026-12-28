"""Source-near-bone surface area and projection extent diagnostic (not footprint segmentation).
Compares fixed anatomical proxy regions to broad reported human patterns; retains all old masks separately."""
import json,numpy as np,vtk
from pathlib import Path as P
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
meta=json.load(open(A/'receipt.json'))['frames'][0]['meta'];helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
B={k:Bone(fn,meta['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
def transform(b,x):return b.rot.apply(x-b.rest)+b.p
def closest(b,V):
 Q=np.empty_like(V);d=np.empty(len(V))
 for i,x in enumerate(V):
  q=[0.,0.,0.];d[i]=b.d.EvaluateFunctionAndGetClosestPoint(x,q);Q[i]=q
 return d,Q
def area(X,F):Y=X[F];return np.linalg.norm(np.cross(Y[:,1]-Y[:,0],Y[:,2]-Y[:,0]),axis=1)/2
rows=[]
for name in ['supraspinatus','infraspinatus','teresMinor','teresMajor','subscapularis']:
 if name=='subscapularis':
  a=vtk.vtkSTLReader();a.SetFileName(str(D/'source/FMA13414.stl'));a.Update();x=vtk_to_numpy(a.GetOutput().GetPoints().GetData()).astype(float);V=np.c_[-(x[:,0]+14),1.70/s+x[:,2]-1341,x[:,1]+72+.08/s];F=vtk_to_numpy(a.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int)
  ds,_=closest(B['scapula'],V);dh,_=closest(B['humerus'],V);O=(abs(ds)<=2)&(abs(dh)>10);I=(abs(dh)<=2)&(abs(ds)>10)
 else:
  z=np.load(D/f'{name}-source.npz');V=z['source'];F=z['faces'];O=z['sourceScapulaCore'];I=z['sourceHumerusCore']
 a=area(V,F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 r={'name':name,'vertices':len(V),'rows':[]}
 for kind,sel,bo in [('origin',O,B['scapula']),('insertion',I,B['humerus'])]:
  # projection of source selected points. Face-projection area is an upper estimate with overlapping projected triangles, not unique footprint.
  d,Q=closest(bo,V[sel]);v,sv,vt=np.linalg.svd(Q-Q.mean(0),full_matrices=False);ext=np.ptp((Q-Q.mean(0))@vt.T,axis=0)
  ax=np.flatnonzero(sel);map=np.full(len(V),-1);map[ax]=np.arange(len(ax));edges=map[E[sel[E].all(1)]];G=coo_matrix((np.ones(2*len(edges)),(np.r_[edges[:,0],edges[:,1]],np.r_[edges[:,1],edges[:,0]])),shape=(len(ax),len(ax))).tocsr()
  c,l=connected_components(G);sz=np.bincount(l);core=sel.copy();core[ax]=l==np.argmax(sz)
  F0=F[sel[F].all(1)];F1=F[sel[F].any(1)];Q0=np.zeros_like(V);Q0[sel]=Q
  row={'region':kind,'vertices':int(sel.sum()),'components':int(c),'mainComponent':int(sz.max()),'sourceAreaAllPins':float(a[sel[F].all(1)].sum()),'sourceAreaAnyPin':float(a[sel[F].any(1)].sum()),'sumProjectedTriangleAreaAllPins':float(area(Q0,F0).sum()),'projectedExtentsMm':ext.tolist(),'projectedBoundsWorldMm':[Q.min(0).tolist(),Q.max(0).tolist()]}
  r['rows'].append(row)
 rows.append(r);print(r,flush=True)
(D/'source-insertion-detail.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'anatomicalReferences':['https://pubmed.ncbi.nlm.nih.gov/18451386/','https://pubmed.ncbi.nlm.nih.gov/28087164/','https://pubmed.ncbi.nlm.nih.gov/28185265/','https://pubmed.ncbi.nlm.nih.gov/22521388/','https://pubmed.ncbi.nlm.nih.gov/21816631/'],'releaseReady':False},indent=2))
