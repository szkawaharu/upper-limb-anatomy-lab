"""Refine the two remaining contact-conforming shape-failing triangles
without moving any pre-existing point. Match exact rational source edge
keys across separate anatomical sheets, so any common contact edge is
subdivided identically on both surfaces. Exact source area/boundary proof;
transition polygons choose admissible actual Float32 triangulation."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter,defaultdict
from functools import lru_cache
import numpy as np,json,hashlib,gzip,sys,importlib.util
D=Path('work0430/results');src='contactalignq';n=int(sys.argv[1]);assert n in (2,4,8);tag=f'alignref{n}';H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
sp=importlib.util.spec_from_file_location('common',Path('work0430/common-map0430.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm)
r=json.load(open(D/f'{src}-geometry0430.json'));parts={};marked={};groups=defaultdict(list)
def ex(p):return tuple(Q.from_float(float(v))for v in p)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scl(a,s):return tuple(x*s for x in a)
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
for row in r['rows']:
 k=row['muscle'];p=D/f'{k}-{src}';X=np.fromfile(str(p)+'-rest.f64','<f8').reshape(-1,3);Y=np.fromfile(str(p)+'-posed.f32','<f4').reshape(-1,3);F=np.fromfile(str(p)+'-faces.u32','<u4').reshape(-1,3);P=np.fromfile(str(p)+'-parents.u32','<u4');oc=np.fromfile(str(p)+'-oldchild.u32','<u4');side=json.loads(gzip.decompress(Path(str(p)+'-exact.json.gz').read_bytes()));v=side['originalConformVertices'];V=[ex(p)for p in X[:v]]+[tuple(Q(q)for q in z['exactWorld'])for z in side['sourceExactNew']]
 assert len(V)==len(X);parts[k]={'X':X,'Y':Y,'F':F,'P':P,'OC':oc,'V':V,'side':side,'row':row}
 for i in row['badAreaChildIDs']:
  f=F[i]
  for a,b in zip(f,np.roll(f,-1)):
   e=tuple(sorted((V[a],V[b])));marked[e]=n;groups[e].append((k,i))
print('marked geometric edges',len(marked),'target faces',sum(len(r['badAreaChildIDs'])for r in r['rows']),flush=True)
rows=[];commonOutputs=defaultdict(set);count=defaultdict(int)
for k,p in parts.items():
 X,Y,F,P,OC,V=p['X'],p['Y'],p['F'],p['P'],p['OC'],p['V'];oldside=p['side'];target=set(p['row']['badAreaChildIDs']);newProv=[];edgeids={};inids={};output=[];parents=[];oldChild=[];history=[];posed=list(Y.copy());mapcache={}
 def map_point(z):
  if z not in mapcache:mapcache[z]=cm.realmap(np.array([[float(c)for c in z]]))[0]
  return mapcache[z]
 def get(fi,b,d):
  f=F[fi];nz=[i for i,v in enumerate(b)if v]
  if len(nz)==1:return int(f[nz[0]])
  z=tuple(sum(Q(int(b[i]),d)*V[f[i]][j]for i in range(3))for j in range(3))
  if len(nz)==2:
   i,j=nz;a,c=int(f[i]),int(f[j]);e=tuple(sorted((a,c)));key=(e,z);lookup=edgeids;eg=tuple(sorted((V[a],V[c])))
  else:key=(fi,z);lookup=inids;eg=None
  if key in lookup:return lookup[key]
  idx=len(V);V.append(z);posed.append(map_point(z));newProv.append({'sourceChild':fi,'exactWorld':[str(x)for x in z]});lookup[key]=idx
  if eg in marked:commonOutputs[(eg,z)].add(tuple(map(float,posed[idx])));count[eg]+=1
  return idx
 for fi,f in enumerate(F):
  ns=[marked.get(tuple(sorted((V[a],V[b]))),1)for a,b in zip(f,np.roll(f,-1))]
  if max(ns)==1:output.append(list(map(int,f)));parents.append(P[fi]);oldChild.append(OC[fi]);continue
  d=n;local=[];B={}
  def vtx(z):
   i=get(fi,z,d);B[i]=tuple(z);return i
  def pos(t):
   a,b,c=[B[i]for i in t];det=orient((a[1],a[2]),(b[1],b[2]),(c[1],c[2]));return det
  if fi in target:
   assert all(q==n for q in ns)
   ids={}
   for a in range(n+1):
    for b in range(n+1-a):ids[(a,b)]=vtx((n-a-b,a,b))
   for a in range(n):
    for b in range(n-a):
     local.append([ids[(a,b)],ids[(a+1,b)],ids[(a,b+1)]])
     if a+b<n-1:local.append([ids[(a+1,b)],ids[(a+1,b+1)],ids[(a,b+1)]])
  else:
   loop=[]
   for i in range(3):
    j=(i+1)%3;q=ns[i]
    for l in range(q):
     z=[0,0,0];z[i]=(q-l)*d//q;z[j]=l*d//q;loop.append(vtx(z))
   def quality(i,j,l):
    t=[loop[i],loop[j],loop[l]];det=pos(t)
    if det<=0:return None
    A=np.array([[float(v)for v in V[i]]for i in t]);Z=np.array([posed[i]for i in t],float);e=N(Z-Z[[1,2,0]])/N(A-A[[1,2,0]]);ar=N(np.cross(Z[1]-Z[0],Z[2]-Z[0]))/N(np.cross(A[1]-A[0],A[2]-A[0]));bad=int(((e<.5)|(e>2)).sum())+int(ar<.5 or ar>2);margin=min(float(e.min()-.5),float(2-e.max()),float(ar-.5),float(2-ar));return bad,margin,t
   @lru_cache(None)
   def solve(a,c):
    if c-a<2:return 0,1.,[]
    best=None
    for b in range(a+1,c):
     q=quality(a,b,c)
     if q is None:continue
     l=solve(a,b);r=solve(b,c)
     if l is None or r is None:continue
     z=(q[0]+l[0]+r[0],min(q[1],l[1],r[1]),l[2]+r[2]+[q[2]])
     if best is None or (z[0],-z[1])<(best[0],-best[1]):best=z
    return best
   z=solve(0,len(loop)-1);assert z is not None;local=z[2]
  assert all(pos(t)>0 for t in local)and sum(pos(t)for t in local)==d*d
  ec=Counter(tuple(sorted((a,b)))for t in local for a,b in zip(t,t[1:]+t[:1]));expected=set()
  for i in range(3):
   j=(i+1)%3;q=ns[i];vs=[]
   for l in range(q+1):
    z=[0,0,0];z[i]=(q-l)*d//q;z[j]=l*d//q;vs.append(vtx(z))
   expected|={tuple(sorted((a,b)))for a,b in zip(vs,vs[1:])}
  assert expected=={e for e,v in ec.items()if v==1}and set(ec.values())<={1,2};output.extend(local);parents.extend([P[fi]]*len(local));oldChild.extend([OC[fi]]*len(local));history.append({'face':fi,'target':fi in target,'children':len(local),'oldParent':int(P[fi])})
 X1=np.array([[float(v)for v in z]for z in V],'<f8');Y1=np.array(posed,'<f4');F1=np.array(output,'<u4');par=np.array(parents,'<u4');oc=np.array(oldChild,'<u4');assert np.array_equal(X1[:len(X)],X)and np.array_equal(Y1[:len(Y)],Y)
 QP=D/f'{k}-{tag}';X1.tofile(str(QP)+'-rest.f64');Y1.tofile(str(QP)+'-posed.f32');F1.tofile(str(QP)+'-faces.u32');par.tofile(str(QP)+'-parents.u32');oc.tofile(str(QP)+'-oldchild.u32');side={**oldside,'sourceExactNew':oldside['sourceExactNew']+newProv};Path(str(QP)+'-exact.json.gz').write_bytes(gzip.compress(json.dumps(side,separators=(',',':')).encode(),mtime=0))
 E=np.unique(np.sort(F1[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);er=N(Y1[E[:,1]].astype(float)-Y1[E[:,0]].astype(float))/N(X1[E[:,1]]-X1[E[:,0]]);ar=lambda z:N(np.cross(z[F1[:,1]]-z[F1[:,0]],z[F1[:,2]]-z[F1[:,0]]));rr=ar(Y1.astype(float))/ar(X1);eb=np.flatnonzero((er<.5)|(er>2)|~np.isfinite(er));ab=np.flatnonzero((rr<.5)|(rr>2)|~np.isfinite(rr));row={'muscle':k,'newVertices':len(X1)-len(X),'newFaces':len(F1)-len(F),'affectedFaces':len(history),'targetFaces':len(target),'edgeBad':len(eb),'areaBad':len(ab),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(rr.min()),float(rr.max())],'badAreaChildIDs':ab.tolist(),'badAreaParentIDs':np.unique(par[ab]).tolist(),'badEdgeIDs':eb.tolist(),'restSHA':H(X1.tobytes()),'posedSHA':H(Y1.tobytes()),'facesSHA':H(F1.tobytes()),'parentsSHA':H(par.tobytes()),'sourceExactCoverageAndBoundary':True,'allPriorVerticesExact':True,'affected':history};rows.append(row);print({j:v for j,v in row.items()if j not in ('affected','badAreaChildIDs','badAreaParentIDs','badEdgeIDs')},flush=True)
assert all(len(x)==1 for x in commonOutputs.values())
result={'scope':__doc__,'n':n,'rows':rows,'markedGeometricEdges':len(marked),'edgePointBytesIdenticalAcrossSheets':True,'distinctNewEdgePoints':len(commonOutputs),'edgeInstances':sum(count.values()),'releaseReady':False};(D/f'{tag}-geometry0430.json').write_text(json.dumps(result,indent=2));print('DONE',len(commonOutputs),sum(count.values()),flush=True)
