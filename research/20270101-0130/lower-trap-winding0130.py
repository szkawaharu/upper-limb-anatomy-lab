"""Inspect source/actual lower trapezius mesh topology and winding to
explain native sign ambiguity in deltoid gap trial. No changes to atlas,
owner constraints, or rendered source. Orientation proof not assumed."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
G=Path('../grid0130');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
ns=json.load(open(G/'deltoid-gap-neighbors0130.json'))['neighbors'];r=next(x for x in ns if x['muscle']=='v59TrapLower');f=r['files']
def read(k):a=f[k];b=Path(a['path']).read_bytes();assert H(b)==a['hash'];return np.frombuffer(b,a['dtype']).reshape(-1,3)
X=read('source');Y=read('positions').astype(float)/S;F0=read('source-faces');F=read('faces');assert np.array_equal(F0,F)
if r['sourceUnits']=='atlas':X=np.c_[-(X[:,0]+14),1.7/S+X[:,2]-1341,X[:,1]+72+.08/S]
elif r['sourceUnits']=='world':X=X/S
else:assert r['sourceUnits']=='mm'
def check(V):
 edges=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);order=np.sort(edges,axis=1);a,b,c=np.unique(order,axis=0,return_inverse=True,return_counts=True);sign=np.where(edges[:,0]==order[:,0],1,-1);balances=np.bincount(b,weights=sign)
 gr=coo_matrix((np.ones(len(a)),(a[:,0],a[:,1])),shape=(len(V),len(V))).tocsr();n,lab=connected_components(gr,directed=False);cl=lab[F[:,0]];assert np.all(lab[F]==cl[:,None]);res=[]
 for k in np.unique(cl):
  tri=V[F[cl==k]];center=tri.mean((0,1));tri=tri-center;vol=np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])).sum()/6;res.append(dict(component=int(k),faces=len(tri),orientedVolumeMm3=float(vol)))
 return dict(vertices=len(V),faces=len(F),edgeIncidence={str(int(k)):int((c==k).sum())for k in np.unique(c)},unbalancedDirectedEdges=int((balances!=0).sum()),components=len(res),componentVolumes=res)
def exactWeld(V,F):
 W,inv=np.unique(V,axis=0,return_inverse=True);FF=inv[F];deg=(FF[:,0]==FF[:,1])|(FF[:,1]==FF[:,2])|(FF[:,0]==FF[:,2]);edge=FF[~deg][:,[[0,1],[1,2],[2,0]]].reshape(-1,2);E,bi,c=np.unique(np.sort(edge,axis=1),axis=0,return_inverse=True,return_counts=True);sign=np.where(edge[:,0]<edge[:,1],1,-1);bal=np.bincount(bi,weights=sign);tri=np.sort(FF[~deg],axis=1);_,mult=np.unique(tri,axis=0,return_counts=True)
 return dict(uniqueVertices=len(W),exactCoincidentDuplicateVertices=len(V)-len(W),collapsedFaces=int(deg.sum()),duplicateUnorientedFaces=int((mult-1).sum()),edgeIncidence={str(int(k)):int((c==k).sum())for k in np.unique(c)},unbalancedDirectedEdges=int((bal!=0).sum()))
out=dict(scope=__doc__,source=check(X),actual=check(Y),sourceExactCoordinateWeld=exactWeld(X,F),actualExactCoordinateWeld=exactWeld(Y,F),releaseReady=False);(G/'lower-trap-winding0130.json').write_text(json.dumps(out,indent=2));print(out)
