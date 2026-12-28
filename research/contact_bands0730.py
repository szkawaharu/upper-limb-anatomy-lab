"""Source-only near-bone bands; fixed proxies are not histological insertions. Evaluate nested thresholds before any target pose."""
import json,numpy as np,vtk
from pathlib import Path as P
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
meta=json.load(open(A/'receipt.json'))['frames'][0]['meta'];helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
B={k:Bone(fn,meta['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]}
def closest(b,V):
 Q=np.empty_like(V);d=np.empty(len(V))
 for i,x in enumerate(V):
  q=[0.,0.,0.];d[i]=b.d.EvaluateFunctionAndGetClosestPoint(x,q);Q[i]=q
 return d,Q
def area(X,F):Y=X[F];return np.linalg.norm(np.cross(Y[:,1]-Y[:,0],Y[:,2]-Y[:,0]),axis=1)/2
rows=[]
for name in ['supraspinatus','infraspinatus','teresMinor','teresMajor']:
 z=np.load(D/f'{name}-source.npz');V=z['source'];F=z['faces'];ds=z['scapulaDistance'];dh=z['humerusDistance'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);fa=area(V,F)
 r={'name':name,'rows':[]}
 for kind,dist,other,bone in [('origin',ds,dh,B['scapula']),('insertion',dh,ds,B['humerus'])]:
  bands=[]
  for t in [.05,.1,.25,.5,1.,2.]:
   sel=(abs(dist)<=t)&(abs(other)>10)
   ax=np.flatnonzero(sel);d,Q=closest(bone,V[sel])
   m=np.full(len(V),-1);m[ax]=np.arange(len(ax));edges=m[E[sel[E].all(1)]];G=coo_matrix((np.ones(2*len(edges)),(np.r_[edges[:,0],edges[:,1]],np.r_[edges[:,1],edges[:,0]])),shape=(len(ax),len(ax))).tocsr();c,l=connected_components(G);sz=np.bincount(l)
   core=sel.copy();core[ax]=l==np.argmax(sz)
   row={'thresholdMm':t,'points':len(ax),'components':int(c),'main':int(sz.max()),'allPinAreaMm2':float(fa[sel[F].all(1)].sum()),'mainAreaMm2':float(fa[core[F].all(1)].sum())}
   for rw,tag in [(sel,'all'),(core,'main')]:
    X=Q[rw[ax]];_,_,VT=np.linalg.svd(X-X.mean(0),full_matrices=False);row[tag+'ProjectionExtent']=np.ptp((X-X.mean(0))@VT.T,axis=0).tolist()
   bands.append(row)
  r['rows'].append({'region':kind,'bands':bands})
 rows.append(r);print(json.dumps(r),flush=True)
(D/'source-contact-bands.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
