"""Source-planar edge fold diagnostic for exact decoded chart. Report new
and worsened bends separately from shape, contact, and rendered appearance."""
from pathlib import Path
import numpy as np,json,sys,hashlib
G=Path('../grid1100');tag=sys.argv[1];base='posterior-proximal-h3-base1030';H=lambda b:hashlib.sha256(b).hexdigest();k='v60DeltPost'
def part(t):
 p=G/(t+'-parts');q=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k)
 def rd(fn,d,h,n=3):
  b=(p/f'{k}-{fn}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,d).reshape(-1,n)
 return rd('decoded','<f8','decodedSHA'),rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1).ravel(),rd('source-mm','<f8','sourceMmSHA')
V,F,pa,X=part(base);W,F1,pa1,X1=part(tag);assert np.array_equal(F,F1)and np.array_equal(pa,pa1)and np.array_equal(X,X1)
edges=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);face=np.repeat(np.arange(len(F)),3);ord=np.lexsort((edges[:,1],edges[:,0]));edges=edges[ord];face=face[ord];assert np.all(edges[::2]==edges[1::2]);adj=face.reshape(-1,2);same=pa[adj[:,0]]==pa[adj[:,1]];adj=adj[same];edges=edges[::2][same];movement=np.any(V!=W,axis=1);aff=movement[F[adj]].any((1,2));adj=adj[aff];edges=edges[aff]
def angles(U):
 T=U[F];N=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);N=N/np.linalg.norm(N,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',N[adj[:,0]],N[adj[:,1]]),-1,1)))
a=angles(V);b=angles(W);src=angles(X);assert src.max(initial=0)<1e-3
new=(a<10)&(b>=10);worse=(a>=10)&(b>a+1);out=dict(scope=__doc__,tag=tag,sourcePlanarAffectedEdges=len(adj),sourceMaxDeg=float(src.max(initial=0)),oldOver10=int((a>=10).sum()),newOver10=int((b>=10).sum()),newThresholdCrossings=int(new.sum()),existingOver10WorsenedMoreThan1=int(worse.sum()),maxBeforeDeg=float(a.max(initial=0)),maxAfterDeg=float(b.max(initial=0)),maxIncreaseDeg=float((b-a).max(initial=0)),examples=[{'edge':edges[i].tolist(),'parent':int(pa[adj[i,0]]),'before':float(a[i]),'after':float(b[i])}for i in np.argsort(b-a)[-12:]],releaseReady=False);(G/(tag+'-crease.json')).write_text(json.dumps(out,indent=2));print(out)
