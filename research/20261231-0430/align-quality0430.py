"""Exact local diagonal flip search within each original conforming child.
No source coordinate, posed coordinate, boundary, or required shared
contact segment may change. Optimize actual Float32 shape with original
bounds, prove exact source triangle coverage again."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter,defaultdict,deque
from functools import lru_cache
import numpy as np,json,gzip,hashlib,shutil
D=Path('work0430/results');tag='contactalign';newtag='contactalignq';H=lambda b:hashlib.sha256(b).hexdigest();N=lambda z:np.linalg.norm(z,axis=-1)
r=json.load(open(D/f'{tag}-geometry0430.json'));rows=[]
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
for row in r['rows']:
 k=row['muscle'];P=D/f'{k}-{tag}';Z=D/f'{k}-{newtag}';X=np.fromfile(str(P)+'-rest.f64','<f8').reshape(-1,3);Y=np.fromfile(str(P)+'-posed.f32','<f4').reshape(-1,3);F=np.fromfile(str(P)+'-faces.u32','<u4').reshape(-1,3);par=np.fromfile(str(P)+'-parents.u32','<u4');oc=np.fromfile(str(P)+'-oldchild.u32','<u4');side=json.loads(gzip.decompress(Path(str(P)+'-exact.json.gz').read_bytes()));n=side['originalConformVertices'];V=[tuple(Q.from_float(float(v))for v in x)for x in X[:n]]+[tuple(Q(v)for v in row['exactWorld'])for row in side['sourceExactNew']];assert len(V)==len(X)
 hmap={q['sourceChild']:q for q in row['affected']};bad=set(int(oc[i])for i in row['badAreaChildIDs']);groups={i:np.flatnonzero(oc==i)for i in bad};output=[];parents=[];oldchild=[];history=[];seen=set()
 def sourceA(T):return cross(sub(V[T[1]],V[T[0]]),sub(V[T[2]],V[T[0]]))
 @lru_cache(None)
 def quality(t):
  a=X[list(t)];b=Y[list(t)].astype(float);length=N(a-a[[1,2,0]]);e=N(b-b[[1,2,0]])/length;ar=N(np.cross(b[1]-b[0],b[2]-b[0]))/N(np.cross(a[1]-a[0],a[2]-a[0]));failure=int(((e<.5)|(e>2)).sum())+int(ar<.5 or ar>2);margin=min(float(e.min()-.5),float(2-e.max()),float(ar-.5),float(2-ar));alt=N(np.cross(a[1]-a[0],a[2]-a[0]))/length.max()
  return failure,margin,float(alt)
 for i in range(len(F)):
  g=int(oc[i])
  if g not in bad:output.append(F[i]);parents.append(par[i]);oldchild.append(g);continue
  if g in seen:continue
  seen.add(g);ids=groups[g];origParent=int(par[ids[0]]);assert (par[ids]==origParent).all();tri=[tuple(map(int,F[j]))for j in ids];req={tuple(q)for q in hmap[g]['constraintEdges']};n0=sourceA(tri[0]);ax=max(range(3),key=lambda i:abs(n0[i]));ab=[i for i in range(3)if i!=ax];sg=1 if orient(tuple(V[tri[0][0]][j]for j in ab),tuple(V[tri[0][1]][j]for j in ab),tuple(V[tri[0][2]][j]for j in ab))>0 else -1
  def ori(a,b,c):return sg*orient(tuple(V[a][j]for j in ab),tuple(V[b][j]for j in ab),tuple(V[c][j]for j in ab))
  def canonical(t):
   a,b,c=t;assert ori(a,b,c)!=0
   if ori(a,b,c)<0:t=(a,c,b)
   j=t.index(min(t));return t[j:]+t[:j]
  def state(T):return tuple(sorted(canonical(t)for t in T))
  def edges(T):
   es=defaultdict(list)
   for i,t in enumerate(T):
    for a,b in zip(t,t[1:]+t[:1]):es[tuple(sorted((a,b)))].append(i)
   return es
  def score(T):
   v=[quality(t)for t in T];return (sum(q[0]for q in v),-min(q[1]for q in v),-min(q[2]for q in v))
  ini=state(tri);es0=edges(ini);boundary={e for e,ls in es0.items()if len(ls)==1};protected=boundary|req
  assert protected<=es0.keys();start=score(ini);best=ini;bs=start;queue=deque([ini]);visited={ini}
  while queue and len(visited)<3500 and bs[0]>0:
   T=queue.popleft();ee=edges(T)
   for (a,b),idx in ee.items():
    if len(idx)!=2 or (a,b)in protected:continue
    i,j=idx;c=next(v for v in T[i]if v not in (a,b));d=next(v for v in T[j]if v not in (a,b));ne=tuple(sorted((c,d)))
    if c==d or ne in ee or ori(c,d,a)*ori(c,d,b)>=0:continue
    A=canonical((c,d,a));B=canonical((d,c,b));assert ori(*A)+ori(*B)==ori(*T[i])+ori(*T[j])
    TT=state([z for m,z in enumerate(T)if m not in (i,j)]+[A,B])
    if TT in visited:continue
    visited.add(TT);v=score(TT)
    if v<bs:best=TT;bs=v
    if v[0]<start[0]+3:queue.append(TT)
  assert sum(ori(*t)for t in best)==sum(ori(*t)for t in ini);ee=edges(best);assert req<=ee.keys()and {e for e,ls in ee.items()if len(ls)==1}==boundary
  history.append({'oldChild':g,'parent':origParent,'triangles':len(ini),'constraints':len(req),'visited':len(visited),'before':start,'after':bs});print(k,history[-1],flush=True);output.extend(best);parents.extend([origParent]*len(best));oldchild.extend([g]*len(best))
 G=np.array(output,'<u4');P1=np.array(parents,'<u4');OC=np.array(oldchild,'<u4');assert len(G)==len(F)
 E=np.unique(np.sort(G[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);er=N(Y[E[:,1]].astype(float)-Y[E[:,0]].astype(float))/N(X[E[:,1]]-X[E[:,0]]);ar=lambda x:N(np.cross(x[G[:,1]]-x[G[:,0]],x[G[:,2]]-x[G[:,0]]));ar1=ar(Y.astype(float))/ar(X);eb=np.flatnonzero((er<.5)|(er>2));ab=np.flatnonzero((ar1<.5)|(ar1>2));G.tofile(str(Z)+'-faces.u32');P1.tofile(str(Z)+'-parents.u32');OC.tofile(str(Z)+'-oldchild.u32')
 for suff in ('-rest.f64','-posed.f32','-exact.json.gz'):shutil.copyfile(str(P)+suff,str(Z)+suff)
 q={**row,'flipSearch':history,'edgeBad':len(eb),'areaBad':len(ab),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar1.min()),float(ar1.max())],'badAreaChildIDs':ab.tolist(),'badAreaParentIDs':np.unique(P1[ab]).tolist(),'badEdgeIDs':eb.tolist(),'facesSHA':H(G.tobytes()),'parentsSHA':H(P1.tobytes())};rows.append(q);print(k,'after',len(eb),len(ab),flush=True)
(D/f'{newtag}-geometry0430.json').write_text(json.dumps({**r,'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
