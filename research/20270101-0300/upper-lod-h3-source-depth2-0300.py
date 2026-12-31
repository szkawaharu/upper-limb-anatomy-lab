"""Exact local previous H24/H6 + second H3 conforming surface partition. Preserve every source
prior hybrid child and original parent; refine a disjoint 48 x 24 x 24 mm patch, propagate
new shared edge subdivisions to exterior neighbors, and prove every
child lies in its correct closed tetrahedron and exact vector area."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import numpy as np,json,gzip,hashlib,time
D=Path('../grid1400'); G=Path('../grid0300'); tag='upper-lod-depth2-h3-0300'; O=G/(tag+'-source0230'); O.mkdir(exist_ok=True)
S=Q(111,20000); H=lambda b:hashlib.sha256(b).hexdigest(); ts=time.time()
P=G/'upper-lod-depth2-h6-0300-source0230'; a=np.load(P/'source.npz'); r=json.load(open(P/'receipt.json'));orig=np.fromfile(G/'upper-lod-depth2-canonical0300/trap-rest-mm.f64','<f8').reshape(-1,3); F0=np.fromfile(G/'upper-lod-depth2-canonical0300/trap-faces.u32','<u4').reshape(-1,3)
assert r['allEdgeIncidence2'] and r['allAreaConservedExact'] and H(orig.tobytes())==r['sourceSHA'] and H(F0.tobytes())==r['originalFacesSHA'] and H(a['faces'].tobytes())==r['facesSHA'] and H(a['parents'].tobytes())==r['parentsSHA']
b=(P/'new-exact.json.gz').read_bytes();assert H(b)==r['coordsGzipSHA']
g=np.load(G/'upper-lod-depth2-partition-h24-p001/trap-source-partition1400.npz')
def canon(v):
 return tuple(Q(float(q))for q in v)
C=[canon(v) for v in orig]+[tuple(Q(v)for v in p)for p in json.loads(gzip.decompress(b))]
priorLevels=a['levels'];N=len(C); F=a['faces']; par=a['parents']; tet=g['tet'][a['h24Children']]; z=np.load('../grid0100/upper-contact-h3-base0100.npz'); lo=tuple(Q(float(x))for x in z['lo']); n=tuple(map(int,z['n'])); hi=tuple(lo[k]+3*(n[k]-1)for k in range(3)); lo4=g['origin']; start=np.rint((z['lo']-lo4)/24).astype(int); end=start+(z['n']-1)//8
inside=((tet[:,:3]>=start)&(tet[:,:3]<end)).all(1);assert (priorLevels[inside]==24).all()
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,t):return tuple(x*t for x in a)
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(a,b,c):return cross(sub(b,a),sub(c,a))
def between(q,a,b):
 d=sub(b,a); ax=next(k for k in range(3)if d[k]); t=(q[ax]-a[ax])/d[ax]; return 0<=t<=1 and add(a,scale(d,t))==q
def clean(p):
 out=[]
 for x in p:
  if not out or out[-1]!=x:out.append(x)
 if len(out)>1 and out[0]==out[-1]:out.pop()
 return out
def split(poly,fn,k):
 val=[fn(p)-k for p in poly]
 if min(val)>=0 or max(val)<=0:return [poly]
 pos=[];neg=[]
 for i,u in enumerate(poly):
  j=(i+1)%len(poly);v=poly[j];a,b=val[i],val[j]
  if a>=0:pos.append(u)
  if a<=0:neg.append(u)
  if a*b<0:
   p=add(u,scale(sub(v,u),a/(a-b)));assert fn(p)==k;pos.append(p);neg.append(p)
 out=[clean(pos),clean(neg)]; assert all(len(p)>=3 for p in out);return out
def checktet(poly):
 center=tuple(sum(p[k]for p in poly)/len(poly)for k in range(3)); u=[(center[k]-lo[k])/3 for k in range(3)]; cell=[min(n[k]-2,u[k]//1)for k in range(3)]; q=[u[k]-cell[k]for k in range(3)]; order=sorted(range(3),key=lambda k:-q[k])
 for p in poly:
  t=[(p[k]-lo[k])/3-cell[k]for k in range(3)]; assert all(0<=x<=1 for x in t)and t[order[0]]>=t[order[1]]>=t[order[2]],(poly,cell,order)
forms=[lambda q,k=k:(q[k]-lo[k])/3 for k in range(3)]+[lambda q,i=i,j=j:((q[i]-lo[i])-(q[j]-lo[j]))/3 for i,j in [(0,1),(0,2),(1,2)]]
edgeMap={}; edgePts=defaultdict(dict); faceMap={}; refined={}
def get(q,i,ids):
 for v in ids:
  if q==C[v]:return v
 for u,v in zip(ids,ids[1:]+ids[:1]):
  if between(q,C[u],C[v]):
   e=tuple(sorted((u,v))); key=(e,q)
   if key not in edgeMap:
    edgeMap[key]=len(C);C.append(q);edgePts[e][q]=edgeMap[key]
   return edgeMap[key]
 key=(i,q)
 if key not in faceMap:faceMap[key]=len(C);C.append(q)
 return faceMap[key]
for i in np.flatnonzero(inside):
 ids=list(map(int,F[i])); p=[C[v]for v in ids]; assert all(all(lo[k]<=v[k]<=hi[k]for k in range(3))for v in p)
 polys=[p]
 for fn in forms:
  v=[fn(x)for x in p]
  for q in range(int(min(v)//1)+1,int(max(v)//1)+1):
   polys=[s for x in polys for s in split(x,fn,Q(q))]
 for poly in polys:checktet(poly)
 refined[int(i)]=[[get(q,int(i),ids)for q in poly]for poly in polys]
print('PriorHybrid patch',len(refined),'edge cuts',len(edgeMap),'new vertices',len(C)-N,flush=True)
# The same exact PriorHybrid edge may touch unsplit exterior children or refined
# polygons along the patch boundary. Add all missing registry points.
def expand(poly,ids):
 out=[]
 for u,v in zip(poly,poly[1:]+poly[:1]):
  out.append(u);p,q=C[u],C[v];d=sub(q,p);ax=next(k for k in range(3)if d[k]); extra=[]
  for x,y in zip(ids,ids[1:]+ids[:1]):
   e=tuple(sorted((x,y)))
   if e not in edgePts:continue
   if between(p,C[x],C[y])and between(q,C[x],C[y]):
    for pt,k in edgePts[e].items():
     if k!=u and k!=v and between(pt,p,q):extra.append(((pt[ax]-p[ax])/d[ax],k))
  out.extend(k for _,k in sorted(set(extra)))
 return out
FF=[];PP=[];CC=[];LL=[]; changed=0;outside=0; finecount=0
for i,row in enumerate(F):
 ids=list(map(int,row)); has=any(tuple(sorted((x,y))) in edgePts for x,y in zip(ids,ids[1:]+ids[:1]))
 if i not in refined and not has:
  FF.append(ids);PP.append(par[i]);CC.append(i);LL.append(int(priorLevels[i]));continue
 local=refined.get(i,[ids]); new=[];vec=area(*(C[j]for j in ids)); total=(Q(0),)*3
 for poly in local:
  poly=expand(poly,ids)
  if len(poly)==3:children=[poly]
  else:
   cent=tuple(sum(C[j][k]for j in poly)/len(poly)for k in range(3));ci=get(cent,i,ids);children=[[u,v,ci]for u,v in zip(poly,poly[1:]+poly[:1])]
  for child in children:
   v=area(*(C[j]for j in child)); assert any(v) and sum(a*b for a,b in zip(v,vec))>0;total=add(total,v);new.append(child)
 assert total==vec
 level=3 if i in refined else int(priorLevels[i])
 if i in refined:
  for child in new:checktet([C[j]for j in child])
  finecount+=len(new)
 elif len(new)>1:outside+=1
 changed+=len(new)>1
 FF+=new;PP += [par[i]]*len(new);CC += [i]*len(new);LL += [level]*len(new)
F1=np.asarray(FF,'<u4');P1=np.asarray(PP,'<u4');C1=np.asarray(CC,'<u4');L1=np.asarray(LL,'u1');assert np.array_equal(P1,par[C1]) and len(np.unique(C1))==len(F)
E=np.sort(F1[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2),dict(zip(*np.unique(cnt,return_counts=True)))
src=np.array([[float(x)for x in p]for p in C],'<f8');np.savez_compressed(O/'source.npz',sourceMm=src,faces=F1,parents=P1,priorHybridChildren=C1,h24Children=a['h24Children'][C1],levels=L1)
p=O/'new-exact.json.gz';p.write_bytes(gzip.compress(json.dumps([[str(v)for v in q]for q in C[len(orig):]],separators=(',',':')).encode(),mtime=0))
out={'scope':__doc__,'tag':tag,'originalParents':len(F0),'sourceVertices':len(orig),'oldPriorHybridVertices':N,'oldPriorHybridChildren':len(F),'localPriorHybridChildren':len(refined),'fineH3Children':finecount,'outsideConformingPriorHybridChildren':outside,'changedPriorHybridChildren':changed,'newVertices':len(C)-N,'hybridVertices':len(C),'hybridFaces':len(F1),'allPriorHybridChildCoverage':True,'allFineChildrenNestedExact':True,'allEdgeIncidence2':True,'allAreaConservedExact':True,'sourceSHA':H(orig.tobytes()),'originalFacesSHA':H(F0.tobytes()),'sourceMmSHA':H(src.tobytes()),'facesSHA':H(F1.tobytes()),'parentsSHA':H(P1.tobytes()),'priorHybridChildrenSHA':H(C1.tobytes()),'h24ChildrenSHA':H(a['h24Children'][C1].tobytes()),'levelsSHA':H(L1.tobytes()),'coordsGzipSHA':H(p.read_bytes()),'arraySHA':H((O/'source.npz').read_bytes()),'seconds':time.time()-ts,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
