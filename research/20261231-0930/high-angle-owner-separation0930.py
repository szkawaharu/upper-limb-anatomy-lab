"""A necessary geometric condition of the original source-attachment model.
If distance between two fixed source vertices after a measured rigid pose
exceeds twice a valid source surface path length, no continuous piecewise
linear surface with all path edge ratios <=2 can preserve both fixed points.
Euclidean ratio alone is only a diagnostic (a folded path may be longer).
Not clinical validation or a request to move attachment points."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation as R
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);ids=rd('sourceIndex')[rd('pins')];group=rd('owners');assert len(ids)==877 and len(np.unique(ids))==877
# Only valid original mesh edges, no artificial bridging of source components.
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);assert not (E[:,0]==E[:,1]).any();w=np.linalg.norm(X[E[:,0]]-X[E[:,1]],axis=1);assert np.all(w>0)
# Preserve original disconnected topology. Additional exact coincident source
# coordinates are separately compared as an explicit seam-linked diagnostic.
# Do not weld or alter original input; seams are zero-length permitted links.
labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];assert len(labels)==len(X) and (labels[F]==labels[F[:,[0]]]).all()
G=coo_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr()
from collections import defaultdict,Counter
groups=defaultdict(list)
for i,v in enumerate(rd('sourceFloat32')):groups[tuple(map(float,v))].append(i)
seams=[(ids[0],j)for ids in groups.values() for j in ids[1:] if labels[ids[0]]!=labels[j]]
if seams:
 ss=np.asarray(seams,dtype=int);Ga=coo_matrix((np.r_[w,w,np.zeros(2*len(ss))],(np.r_[E[:,0],E[:,1],ss[:,0],ss[:,1]],np.r_[E[:,1],E[:,0],ss[:,1],ss[:,0]])),shape=(len(X),len(X))).tocsr()
else:Ga=G

A,B=np.triu_indices(len(ids),1);sel=group[A]!=group[B];A=A[sel];B=B[sel];src=np.linalg.norm(X[ids[A]]-X[ids[B]],axis=1);assert np.all(src>0)
p=Path('research/20261231-0330/stock-broad-receipt0330.json.gz');r=json.load(gzip.open(p));assert r['allPassed'] and not r['failures']
rows=[]
for c in r['poses']:
 a=c['angle'];bones=c['meta']['bones'];Z=X[ids].copy()
 for g,k in [(1,'scapula'),(2,'humerus')]:
  b=bones[k];sel=group==g;Z[sel]=R.from_quat(b['q']).apply(Z[sel]-np.array(b['rest'])/S)+np.array(b['p'])/S
 dist=np.linalg.norm(Z[A]-Z[B],axis=1);ratio=dist/src
 for u,v in [(0,1),(0,2),(1,2)]:
  sel=((group[A]==u)&(group[B]==v))|((group[A]==v)&(group[B]==u));i=np.flatnonzero(sel);j=i[np.argmax(ratio[i])];jl=i[np.argmin(ratio[i])];high=i[ratio[i]>2+1e-8];low=i[ratio[i]<.5-1e-8]
  rows.append({'angle':a,'groups':[u,v],'mode':'fixedOnlyPair'if 1 in (u,v)else 'commonPair','compared':len(i),'euclideanStretchOver2':len(high),'maxEuclideanStretch':float(ratio[j]),'euclideanUnderPoint5':len(low),'minEuclideanRatio':float(ratio[jl]),'minimumRatioPins':[int(ids[A[jl]]),int(ids[B[jl]])],'minimumRatioSourceDistanceMm':float(src[jl]),'minimumRatioPosedDistanceMm':float(dist[jl]),'worstPins':[int(ids[A[j]]),int(ids[B[j]])],'worstSourceDistanceMm':float(src[j]),'worstPosedDistanceMm':float(dist[j]),'necessaryPathFailures':[],'violatingSourceComponentPairs':[{ 'labels':list(k),'count':v} for k,v in sorted(Counter(tuple(sorted((int(labels[ids[A[j]]]),int(labels[ids[B[j]]]))))for j in high).items())],'finiteUnweldedPaths':0,'finiteSeamLinkedPaths':0,'seamLinkedPathFailures':[]})
  # Restrict graph search to the only pairs that could violate a valid path.
  if len(high):
   # Dijkstra for each distinct source pin to all requested destination pins.
   for ia in np.unique(A[high]):
    hit=high[A[high]==ia];target=ids[B[hit]]
    dd,pred=dijkstra(G,directed=False,indices=int(ids[ia]),return_predecessors=True);da,pa=dijkstra(Ga,directed=False,indices=int(ids[ia]),return_predecessors=True)
    for ix,bid in zip(hit,target):
     d=dd[bid];d1=da[bid]
     rows[-1]['finiteUnweldedPaths']+=int(np.isfinite(d));rows[-1]['finiteSeamLinkedPaths']+=int(np.isfinite(d1))
     if np.isfinite(d1) and dist[ix]>2*d1+1e-7:
      path=[int(bid)]
      while path[-1]!=int(ids[ia]):path.append(int(pa[path[-1]]));assert path[-1]>=0 and len(path)<=len(X)
      path=path[::-1];d0=float(np.linalg.norm(np.diff(X[path],axis=0),axis=1).sum());assert abs(d0-d1)<1e-7
      rows[-1]['seamLinkedPathFailures'].append({'sourcePins':[int(ids[ia]),int(bid)],'sourceGraphPathMm':d0,'posedDistanceMm':float(dist[ix]),'requiredAverageStretchLower':float(dist[ix]/d0),'sourcePath':path})
     if not (np.isfinite(d) and dist[ix]>2*d+1e-7):continue
     path=[int(bid)]
     while path[-1]!=int(ids[ia]):path.append(int(pred[path[-1]]));assert path[-1]>=0 and len(path)<=len(X)
     path=path[::-1];d0=float(np.linalg.norm(np.diff(X[path],axis=0),axis=1).sum());assert abs(d0-d)<1e-7
     rows[-1]['necessaryPathFailures'].append({'sourcePins':[int(ids[ia]),int(bid)],'sourceGraphPathMm':d0,'posedDistanceMm':float(dist[ix]),'requiredAverageStretchLower':float(dist[ix]/d0),'sourcePath':path})
  print(a,u,v,'euclidean>2',len(high),'max',float(ratio[j]),'path failures',len(rows[-1]['necessaryPathFailures']),flush=True)
q={'exactCoincidentCrossComponentLinks':len(seams),'scope':__doc__,'sourceSHA':M['files']['sourceFloat32']['sha256'],'facesSHA':M['files']['faces']['sha256'],'rigReceiptSHA':H(p.read_bytes()),'rows':rows,'releaseReady':False};Path('research/20261231-0930/high-angle-owner-separation0930.json').write_text(json.dumps(q,indent=2))
