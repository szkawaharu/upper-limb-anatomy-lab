"""Independent same-source surface crease diagnosis: exact conforming
child edges within an original planar parent are distinguished from
original source edges. A large new dihedral is a chart-discontinuity
clue, not a clinical judgement or proof of visible flap."""
from pathlib import Path
import numpy as np,json,sys,hashlib
D=Path('../grid1400');G=Path('../grid2300');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
tags=sys.argv[1:] or ['mid-contact-alpha-polish2130-5','direct-guided-wide-mid-feedback2230']
def norm(V,F):
 X=V[F];a=np.cross(X[:,1]-X[:,0],X[:,2]-X[:,0]);m=np.linalg.norm(a,axis=1);assert (m>0).all();return a/m[:,None]
def load(tag,k):
 P=D/(tag+'-parts');r=next(a for a in json.load(open(P/'receipt.json'))['rows']if a['id']==k)
 def rd(name,dtype,sha,dim=3):
  b=(P/f'{k}-{name}.bin').read_bytes();assert H(b)==r[sha];return np.frombuffer(b,dtype).reshape(-1,dim)
 X=rd('source-mm','<f8','sourceMmSHA');Y=rd('decoded','<f8','decodedSHA')/S;F=rd('faces','<u4','facesSHA');pa=rd('parents','<u4','parentSHA',1).ravel();return X,Y,F,pa,r
rows=[];witness=[]
for k in ['v60DeltMid','v60DeltPost']:
 X,Y,F,pa,r=load(tags[0],k);E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ids=np.repeat(np.arange(len(F)),3);i=np.lexsort((E[:,1],E[:,0]));E=E[i];ids=ids[i]
 assert np.array_equal(E[::2],E[1::2]);edge=E[::2];adj=np.c_[ids[::2],ids[1::2]];same=pa[adj[:,0]]==pa[adj[:,1]];L=np.linalg.norm(X[edge[:,0]]-X[edge[:,1]],axis=1)
 def angles(V):
  N=norm(V,F);return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',N[adj[:,0]],N[adj[:,1]]),-1,1)))
 src=angles(X);assert np.max(src[same],initial=0)<.001
 base=angles(Y)
 for tag in tags:
  X1,Y1,F1,pa1,r1=load(tag,k);assert np.array_equal(X,X1)and np.array_equal(F,F1)and np.array_equal(pa,pa1);a=angles(Y1);change=a-base
  q=dict(tag=tag,muscle=k,edges=len(edge),withinParent=int(same.sum()),withinMax=float(a[same].max()),withinQuantiles=np.quantile(a[same],[.5,.9,.95,.99,.999]).tolist(),within={str(t):dict(count=int((same&(a>t)).sum()),edgeLengthMm=float(L[same&(a>t)].sum()),newVsBaseline=int((same&(a>t)&(base<=t)).sum()),removedVsBaseline=int((same&(a<=t)&(base>t)).sum()))for t in [15,30,45,60,90]},sourceEdgeExcess={str(t):int((~same&(a-src>t)).sum())for t in [15,30,45,60]})
  rows.append(q);print(tag,k,q['within'],q['withinMax'],flush=True)
  # Preserve all high parent-internal edges for source/visible analysis, not just an arbitrary worst list.
  idx=np.flatnonzero(same&(a>30))
  for j in idx:
   v=edge[j];pair=adj[j];witness.append(dict(tag=tag,muscle=k,edge=list(map(int,v)),adjacentFaces=list(map(int,pair)),parent=int(pa[pair[0]]),sourceMidMm=X[v].mean(0).tolist(),posedMidMm=Y1[v].mean(0).tolist(),sourceDihedralDeg=float(src[j]),posedDihedralDeg=float(a[j]),baselineDeg=float(base[j]),sourceLengthMm=float(L[j])))
import gzip
(G/'crease-diagnostic2300.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
(G/'crease-witnesses2300.json.gz').write_bytes(gzip.compress(json.dumps(witness,separators=(',',':')).encode(),mtime=0))
