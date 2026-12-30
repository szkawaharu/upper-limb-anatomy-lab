"""Research source-contact-conforming arrangement on the selected five
muscle meshes. Split exact rational source intersection polylines on both
sheets, propagate edge cuts and enforce shared segment geometry with an
exact planar triangle cavity retriangulation. Existing source and posed
vertices immutable; no new owner metadata. Non-dyadic new points retain
authoritative rational coordinates, F64 is only evaluation representation."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import lru_cache
import numpy as np,json,hashlib,gzip,importlib.util
D=Path('work0430/results');R=Path('/tmp/stock-trap0330/reference');SRC='conform1ear';TAG='contactsafe';H=lambda b:hashlib.sha256(b).hexdigest();N=lambda z:np.linalg.norm(z,axis=-1)
sp=importlib.util.spec_from_file_location('common',Path('work0430/common-map0430.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);keys=cm.keys5
code=Path('work0330/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def ex(p):return tuple(Q.from_float(float(v))for v in p)
parts={}
for k in keys:
 p=D/f'{k}-{SRC}';X=np.fromfile(str(p)+'-rest.f64','<f8').reshape(-1,3);F=np.fromfile(str(p)+'-faces.u32','<u4').reshape(-1,3);Y=np.fromfile(str(p)+'-posed.f32','<f4').reshape(-1,3);P=np.fromfile(str(p)+'-parents.u32','<u4');parts[k]={'X':X,'F':F,'Y':Y,'P':P,'Q':[ex(v)for v in X]}
def point_t(a,b,p):
 d=sub(b,a)
 if not any(d):return None
 k=next(i for i in range(3)if d[i]);t=(p[k]-a[k])/d[k]
 return t if 0<=t<=1 and add(a,sc(d,t))==p else None
def contacts(A,B):
 n=cross(sub(A[1],A[0]),sub(A[2],A[0]));m=cross(sub(B[1],B[0]),sub(B[2],B[0]));d=cross(n,m);assert any(n)and any(m)
 if any(d):
  a=section(A,B,m);b=section(B,A,n)
  if not a or not b:return []
  k=max(range(3),key=lambda k:abs(d[k]));lo=max(min(p[k]for p in a),min(p[k]for p in b));hi=min(max(p[k]for p in a),max(p[k]for p in b))
  if lo>hi:return []
  p=add(a[0],sc(d,(lo-a[0][k])/d[k]));q=add(a[0],sc(d,(hi-a[0][k])/d[k]));return [p]if p==q else [p,q]
 if dot(sub(A[0],B[0]),m):return []
 poly=A
 for i,j in [(0,1),(1,2),(2,0)]:
  e=sub(B[j],B[i])
  def side(p):return dot(cross(e,sub(p,B[i])),m)
  if not poly:return []
  out=[]
  for p,q in zip(poly,poly[1:]+poly[:1]):
   x=side(p);y=side(q)
   if x>=0:out.append(p)
   if x*y<0:out.append(add(p,sc(sub(q,p),x/(x-y))))
  poly=list(dict.fromkeys(out))
 if len(poly)<=2:return poly
 if classifyQ(A,B)[0]=='area':return poly # polygon boundary constraint
 # collinear more than two, take extrema
 a,b=max(((x,y)for x in poly for y in poly),key=lambda pq:norm2(sub(*pq)))
 return [a]if a==b else[a,b]
def proj_for(T):
 n=cross(sub(T[1],T[0]),sub(T[2],T[0]));j=max(range(3),key=lambda j:abs(n[j]));ij=[i for i in range(3)if i!=j];f=lambda p:(p[ij[0]],p[ij[1]])
 A=[f(p)for p in T];raw=orient(A[0],A[1],A[2]);assert raw;return f,1 if raw>0 else -1
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def segment_cross(a,b,c,d,pr):
 u,v,w,z=map(pr,[a,b,c,d]);r=(v[0]-u[0],v[1]-u[1]);s=(z[0]-w[0],z[1]-w[1]);cross2=lambda x,y:x[0]*y[1]-x[1]*y[0];den=cross2(r,s)
 if not den:return None
 h=(w[0]-u[0],w[1]-u[1]);t=cross2(h,s)/den;v1=cross2(h,r)/den
 if 0<=t<=1 and 0<=v1<=1:
  p=add(a,sc(sub(b,a),t));q=add(c,sc(sub(d,c),v1));assert p==q;return p
 return None
parentpairs=set()
for mode in ('inner','self'):
 j=json.load(open(D/f'exact-{SRC}-{mode}/receipt.json'))
 for r in j['rows']:
  for w in r['childNewWitnesses']:
   if w[4]!='separated':parentpairs.add((r['pair'][0],r['pair'][1],int(w[2]),int(w[3])))
skip={('v58RhomboidMinor', 'v58RhomboidMajor', 1398, 4807), ('v58RhomboidMinor', 'v58RhomboidMajor', 2648, 7669), ('v58RhomboidMinor', 'v58RhomboidMajor', 1694, 6307), ('v58RhomboidMinor', 'v58RhomboidMajor', 2500, 7669), ('v58RhomboidMinor', 'v58RhomboidMajor', 2614, 7669), ('v58RhomboidMajor', 'v59TrapLower', 15118, 35437)}
excluded={q for q in parentpairs if q in skip or (q[0]=='v59TrapLower' and q[2]==28429) or (q[1]=='v59TrapLower' and q[3]==28429) or (q[0]=='v58RhomboidMajor' and q[2]==18188) or (q[1]=='v58RhomboidMajor' and q[3]==18188)};parentpairs-=excluded
print('target source-contact parent pairs',len(parentpairs),'excluded after prior exact failures',sorted(excluded),flush=True)
points=defaultdict(set);segments=defaultdict(set);globalPoints=set();contactsN=0;types=Counter()
for k,l,pi,pj in sorted(parentpairs):
 p=parts[k];q=parts[l];I=np.flatnonzero(p['P']==pi);J=np.flatnonzero(q['P']==pj);T=p['X'][p['F'][I]];U=q['X'][q['F'][J]]
 lo=T.min(1);hi=T.max(1);l0=U.min(1);h0=U.max(1)
 cand=np.argwhere(((lo[:,None]<=h0[None])&(hi[:,None]>=l0[None])).all(2))
 for ii,jj in cand:
  i,j=int(I[ii]),int(J[jj]);a=[p['Q'][v]for v in p['F'][i]];b=[q['Q'][v]for v in q['F'][j]];c=contacts(a,b)
  if not c:continue
  typ=classifyQ(a,b)[0];types[typ]+=1;contactsN+=1;globalPoints.update(c)
  for face in [(k,i),(l,j)]:
   points[face].update(c)
   if len(c)>1:
    for u,v in zip(c,c[1:]+c[:1]):
     if u!=v:segments[face].add(tuple(sorted((u,v))))
print('source child intersections',contactsN,'types',dict(types),'faces',len(points),'points',len(globalPoints),flush=True)
# Split all crossings of contact segments in the same existing source face,
# then propagate identical global source points along every contact segment.
for (k,i),ss in segments.items():
 p=parts[k];T=[p['Q'][v]for v in p['F'][i]];pr,sg=proj_for(T);ss=list(ss)
 import itertools
 for (a,b),(c,d) in itertools.combinations(ss,2):
  z=segment_cross(a,b,c,d,pr)
  if z is not None:globalPoints.add(z)
for face,ss in segments.items():
 for a,b in ss:
  for p in globalPoints:
   if point_t(a,b,p)is not None:points[face].add(p)
print('global exact point closure',len(globalPoints),flush=True)
# Edge subdivision must propagate across EVERY source face sharing the edge.
edgepoints=defaultdict(set);edgeinc=defaultdict(list)
for k,p in parts.items():
 for i,f in enumerate(p['F']):
  for u,v in zip(f,np.roll(f,-1)):edgeinc[(k,min(int(u),int(v)),max(int(u),int(v)))].append(i)
for (k,i),ps in list(points.items()):
 p=parts[k];f=p['F'][i]
 for z in ps:
  for a,b in zip(f,np.roll(f,-1)):
   a,b=int(a),int(b);t=point_t(p['Q'][a],p['Q'][b],z)
   if t is not None and 0<t<1:edgepoints[(k,min(a,b),max(a,b))].add(z)
for (k,a,b),ps in edgepoints.items():
 for i in edgeinc[(k,a,b)]:points[(k,i)].update(ps)
print('marked edge count',len(edgepoints),'affected faces',len(points),'max incidence',max(map(len,edgeinc.values())),flush=True)
rows=[];commonOutputs=defaultdict(list)
for k,p in parts.items():
 X,F,Y,par=p['X'],p['F'],p['Y'],p['P'];V=list(p['Q']);edgeids={};insideids={};sourceProv=[];allfaces=[];allpar=[];allOldChild=[];history=[]
 def vget(face,z):
  f=F[face]
  for i in f:
   if V[i]==z:return int(i)
  for a,b in zip(f,np.roll(f,-1)):
   a,b=int(a),int(b);t=point_t(V[a],V[b],z)
   if t is not None and 0<t<1:
    key=(min(a,b),max(a,b),z);lookup=edgeids;break
  else:key=(face,z);lookup=insideids
  if key in lookup:return lookup[key]
  i=len(V);V.append(z);lookup[key]=i;sourceProv.append({'sourceChild':face,'exactWorld':[str(x)for x in z]});return i
 for fi,f in enumerate(F):
  if (k,fi)not in points:allfaces.append(list(map(int,f)));allpar.append(int(par[fi]));allOldChild.append(fi);continue
  ps=points[(k,fi)];T=[V[i]for i in f];proj,sg=proj_for(T);coords={}
  def pt(i):
   if i not in coords:coords[i]=proj(V[i])
   return coords[i]
  def ori(a,b,c):return sg*orient(pt(a),pt(b),pt(c))
  def pos(t):
   a,b,c=t;assert ori(a,b,c)!=0;return t if ori(a,b,c)>0 else (a,c,b)
  tris=[tuple(map(int,f))];ids={z:vget(fi,z)for z in sorted(ps)}
  # Insert all exact points, including edge propagation, before constraints.
  for z,w in ids.items():
   if any(w in t for t in tris):continue
   hit=[];new=[]
   for t in tris:
    v=list(t);ds=[ori(v[i],v[(i+1)%3],w)for i in range(3)]
    if min(ds)<0:new.append(t);continue
    hit.append(t)
    zero=[i for i,d in enumerate(ds)if d==0]
    if not zero:new.extend([pos((v[i],v[(i+1)%3],w))for i in range(3)])
    else:
     assert len(zero)==1,(k,fi,ds,z);i=zero[0];a,b,c=v[i],v[(i+1)%3],v[(i+2)%3];new.extend([pos((a,w,c)),pos((w,b,c))])
   assert hit,(k,fi,z);tris=new
  def edges(T):return {tuple(sorted((a,b)))for t in T for a,b in zip(t,t[1:]+t[:1])}
  def ear(poly):
   # Exact oriented ear clipping of a simple rational polygon; skip ears
   # that would bypass another collinear/interior polygon vertex.
   ss=sum(pt(a)[0]*pt(b)[1]-pt(a)[1]*pt(b)[0]for a,b in zip(poly,poly[1:]+poly[:1]))*sg
   assert ss!=0
   if ss<0:poly=list(reversed(poly))
   poly=list(poly);out=[]
   while len(poly)>3:
    candidates=[]
    for j,v in enumerate(poly):
     a=poly[j-1];b=v;c=poly[(j+1)%len(poly)];n=ori(a,b,c)
     if n<=0:continue
     if any(min(ori(a,b,x),ori(b,c,x),ori(c,a,x))>=0 for x in poly if x not in (a,b,c)):continue
     candidates.append((n,j,(a,b,c)))
    assert candidates,(k,fi,poly)
    _,j,t=max(candidates,key=lambda q:(q[0],-q[1]));out.append(t);del poly[j]
   out.append(pos(tuple(poly)));return out
  req=set()
  for a,b in segments.get((k,fi),[]):
   pts=sorted([(point_t(a,b,z),v)for z,v in ids.items()if point_t(a,b,z)is not None]);assert pts[0][0]==0 and pts[-1][0]==1
   for (t,u),(s,v) in zip(pts,pts[1:]):
    if u!=v:req.add(tuple(sorted((u,v))))
  done=set()
  def inside_interval(t,a,b):
   # Exact clipping of open segment to triangle strict interior.
   lo=Q(0);hi=Q(1)
   for i,j in zip(t,t[1:]+t[:1]):
    u=ori(i,j,a);v=ori(i,j,b);w=v-u
    if not w:
     if u<=0:return None
    elif w>0:lo=max(lo,-u/w)
    else:hi=min(hi,-u/w)
   if hi<=lo:return None
   mid=(lo+hi)/2
   if all(ori(i,j,a)+(ori(i,j,b)-ori(i,j,a))*mid>0 for i,j in zip(t,t[1:]+t[:1])):return lo,hi
   return None
  for a,b in sorted(req):
   e=tuple(sorted((a,b)))
   if e in edges(tris):done.add(e);continue
   cavity=[t for t in tris if inside_interval(t,a,b)is not None];assert cavity,(k,fi,e)
   ec=Counter(tuple(sorted((u,v)))for t in cavity for u,v in zip(t,t[1:]+t[:1]));border=[q for q,w in ec.items()if w==1];adj=defaultdict(list)
   for u,v in border:adj[u].append(v);adj[v].append(u)
   assert all(len(x)==2 for x in adj.values())and a in adj and b in adj,(k,fi,e,[(u,len(v))for u,v in adj.items()])
   paths=[]
   for nxt in adj[a]:
    path=[a,nxt]
    while path[-1]!=b:
     cur=path[-1];prev=path[-2];v=next(x for x in adj[cur]if x!=prev);assert v not in path;path.append(v)
    paths.append(path)
   assert set(paths[0][1:-1]).isdisjoint(paths[1][1:-1]);assert all(len(v)>=3 for v in paths)
   keep=[t for t in tris if t not in cavity];tris=keep+ear(paths[0])+ear(paths[1]);assert e in edges(tris)and done<=edges(tris);done.add(e)
  assert req<=edges(tris)
  # Source exact per-child area, orientation, and boundary conservation.
  a0=ori(*map(int,f));assert a0>0 and sum(ori(*t)for t in tris)==a0
  ec=Counter(tuple(sorted((u,v)))for t in tris for u,v in zip(t,t[1:]+t[:1]));assert set(ec.values())<={1,2}
  expected=set()
  for a,b in zip(f,np.roll(f,-1)):
   a,b=int(a),int(b);zz=[(Q(0),a),(Q(1),b)]
   for z in edgepoints.get((k,min(a,b),max(a,b)),set()):zz.append((point_t(V[a],V[b],z),ids[z]))
   zz.sort();expected|={tuple(sorted((u,v)))for (_,u),(_,v)in zip(zz,zz[1:])}
  assert expected=={e for e,n in ec.items()if n==1},(k,fi,expected,{e for e,n in ec.items()if n==1})
  allfaces.extend(tris);allpar.extend([int(par[fi])]*len(tris));allOldChild.extend([fi]*len(tris));history.append({'sourceChild':fi,'parent':int(par[fi]),'children':len(tris),'constraintSegments':len(req),'constraintEdges':[list(x)for x in sorted(req)]})
 X1=np.array([[float(t)for t in z]for z in V],'<f8');F1=np.array(allfaces,'<u4');par1=np.array(allpar,'<u4');oc=np.array(allOldChild,'<u4');Y1=np.concatenate([Y,cm.realmap(X1[len(X):])]).astype('<f4');assert np.array_equal(X1[:len(X)],X)and np.array_equal(Y1[:len(Y)],Y)
 for i,z in enumerate(V):
  if z in globalPoints:commonOutputs[z].append((k,i,tuple(map(float,Y1[i]))))
 G=D/f'{k}-{TAG}';X1.tofile(str(G)+'-rest.f64');F1.tofile(str(G)+'-faces.u32');Y1.tofile(str(G)+'-posed.f32');par1.tofile(str(G)+'-parents.u32');oc.tofile(str(G)+'-oldchild.u32');side={'originalConformVertices':len(X),'sourceExactNew':sourceProv};Path(str(G)+'-exact.json.gz').write_bytes(gzip.compress(json.dumps(side,separators=(',',':')).encode(),mtime=0))
 E=np.unique(np.sort(F1[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);er=N(Y1[E[:,1]].astype(float)-Y1[E[:,0]].astype(float))/N(X1[E[:,1]]-X1[E[:,0]]);ar=lambda z:N(np.cross(z[F1[:,1]]-z[F1[:,0]],z[F1[:,2]]-z[F1[:,0]]));rr=ar(Y1.astype(float))/ar(X1);badE=np.flatnonzero((er<.5)|(er>2)|~np.isfinite(er));badA=np.flatnonzero((rr<.5)|(rr>2)|~np.isfinite(rr));row={'muscle':k,'oldVertices':len(X),'newVertices':len(X1)-len(X),'oldFaces':len(F),'newFaces':len(F1)-len(F),'affectedChildren':len(history),'exactAreaBoundaryAll':True,'constraintSegments':sum(q['constraintSegments']for q in history),'allOriginalCoordinatesExact':True,'edgeBad':len(badE),'areaBad':len(badA),'edgeRange':[float(np.nanmin(er)),float(np.nanmax(er))],'areaRange':[float(np.nanmin(rr)),float(np.nanmax(rr))],'badAreaParentIDs':np.unique(par1[badA]).tolist(),'badAreaChildIDs':badA.tolist(),'badEdgeIDs':badE.tolist(),'restSHA':H(X1.tobytes()),'facesSHA':H(F1.tobytes()),'posedSHA':H(Y1.tobytes()),'parentsSHA':H(par1.tobytes()),'affected':history};rows.append(row);print({j:v for j,v in row.items()if j not in ('affected','badAreaChildIDs','badAreaParentIDs','badEdgeIDs')},flush=True)
 (D/f'{TAG}-geometry0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'targetParentPairs':len(parentpairs),'excludedParentPairs':[list(q)for q in sorted(excluded)],'sourceChildIntersections':contactsN,'sourceTypes':dict(types),'edgeCuts':len(edgepoints),'globalSourceContactPoints':len(globalPoints),'releaseReady':False},indent=2))
mismatches=[]
for z,ls in commonOutputs.items():
 if len({x[2]for x in ls})!=1:mismatches.append((z,ls))
assert set(commonOutputs)==globalPoints;assert not mismatches,mismatches[:3]
result={'scope':__doc__,'rows':rows,'targetParentPairs':len(parentpairs),'excludedParentPairs':[list(q)for q in sorted(excluded)],'sourceChildIntersections':contactsN,'sourceTypes':dict(types),'edgeCuts':len(edgepoints),'globalSourceContactPoints':len(globalPoints),'sharedContactAllMappedBytesIdentical':True,'duplicateSheetContactPoints':sum(len(ls)>1 for ls in commonOutputs.values()),'releaseReady':False};(D/f'{TAG}-geometry0430.json').write_text(json.dumps(result,indent=2));print('DONE',len(commonOutputs),'exact shared bytes',flush=True)
