"""Exact source vs link-candidate rest surface triangle-pair checks.
Static source diagnosis; do not alter fixed attachment positions."""
from pathlib import Path as P
import json,hashlib,struct,subprocess,numpy as np,vtk,sys
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
W=P('recovery1229-0530');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));from linear_shared_feature import certify_shared
ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
src=P('recovery1227-2300/work/center_mutual2300.py').read_text();a=src.index('def pairs(');b=src.index('def report(',a);exec(compile(src[a:b],'verified exact pair broad phase','exec'))
def comp(V,F):
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);G=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();_,lb=connected_components(G,directed=False);ix=np.flatnonzero(lb==np.argmax(np.bincount(lb)));sel=np.flatnonzero(lb[F[:,0]]==lb[ix[0]]);return ix,sel
def shared(V,F):
 inc={}
 for i,f in enumerate(F):
  for x in f:inc.setdefault(int(x),[]).append(i)
 pp=np.array(sorted({tuple(sorted((i,j)))for v in inc for i in inc[v]for j in inc[v]if i!=j}),int);fa=F[pp[:,0]];fb=F[pp[:,1]];m=fa[:,:,None]==fb[:,None,:];ma=m.any(2);mb=m.any(1);c=ma.sum(1);results=[]
 for k in [1,2]:
  ix=c==k;p=pp[ix];a=fa[ix];b=fb[ix];s0=ma[ix];s1=mb[ix];S=a[s0].reshape(-1,k);A=a[~s0].reshape(-1,3-k);B=b[~s1].reshape(-1,3-k);bad=[]
  for st in range(0,len(p),4096):
   f,_=certify_shared(V,V,S[st:st+4096],A[st:st+4096],B[st:st+4096],max_depth=0);bad.extend(p[st:st+4096][list(f.keys())].tolist())
  results.append({'sharedCount':k,'pairs':len(p),'unresolvedPairs':bad,'unresolved':len(bad)})
 return results
P0=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas/FMA34684.stl');b=P0.read_bytes();assert H(b)=='685c2c3b8e24b7a31e2274749b5306d96880420feb035ea4ecce5fb2d0993ac0';dt=np.dtype([('normal','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);tr=np.frombuffer(b,dt,offset=84)['v'];U,I=np.unique(tr.reshape(-1,3),axis=0,return_inverse=True);R=np.c_[-(U[:,0].astype(float)+14),1.70/s+U[:,2].astype(float)-1341,U[:,1].astype(float)+72+.08/s];F=I.reshape(-1,3)
npz=P('recovery1229-0530/link-restsafe/v60DeltPost-link.npz');q=np.load(npz);A=q['positionsMm'];B=q['faces'].astype(int);raw=q['rawIndices'];assert np.array_equal(R[raw],A)
rows=[]
for name,V,G,mapr in [('raw',R,F,np.arange(len(R))),('link',A,B,raw)]:
 ix,sel=comp(V,G);affected=sel;a,u,n=hits(V,G,V,G,True);# include complete major face vs all components, separate tiny source fragments only if intersection is real
 sharedResult=shared(V,G[sel]); print(name,'shared',[(z['sharedCount'],z['unresolved'])for z in sharedResult],flush=True)
 row={'sharedMajor':sharedResult,'name':name,'faces':len(G),'majorFaces':len(sel),'majorVertices':len(ix),'nonadjacentExactIntersections':len(a),'unresolved':len(u),'pairs':sorted(a),'unresolvedPairs':sorted(u),'rawVertexTriples':[np.array([mapr[G[i]],mapr[G[j]]]).tolist()for i,j in sorted(a)],'aabbPairs':n}
 rows.append(row);print(name,len(a),len(u),n,'raw vertices',row['rawVertexTriples'][:8],flush=True)
 (W/'restsafe-full-result.json').write_text(json.dumps({'rows':rows,'releaseReady':False},indent=2))
