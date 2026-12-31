"""Conforming exact mixed H8/H4 source mesh. Only original parent
triangles intersecting any node-patched fine tetra are refined;
neighboring coarse triangles receive missing exact edge subdivisions.
Both original partitions preserve source parent topology and area.
Every source fine tetra is proven contained in one coarse tetra.
No mesh simplification tolerance or contact/release claim."""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import numpy as np,json,gzip,hashlib,sys,time
D=Path('../grid1400');G=Path('../grid1500');tag=sys.argv[1]if len(sys.argv)>1 else 'middle-a105-h4-nulllocal1530';name=tag+'-hybrid1600';O=G/(name+'-source');O.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
z=np.load(G/(name+'-meta.npz'));patch=z['patchIndex'];orig=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);F0=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3);N0=len(orig)
def canonical(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
X0=[canonical(v)for v in orig];a4,a8={},{}
for h,holder in [(4,a4),(8,a8)]:
 P=D/f'middle-canonical-partition-h{h}-p000';stem='middle-canonical-partition1430';a=np.load(P/(stem+'.npz'));r=json.load(open(P/(stem+'.json')));assert r['exactAreaConservedAllNondegenerateCutParents']and r['closedEdgeIncidence2'] and r['parentCoverage']==len(F0);assert H(F0.tobytes())==r['sourceFacesSHA'];assert H(a['faces'].tobytes())==r['facesSHA']and H(a['parent'].tobytes())==r['parentsSHA']and H(a['tet'].tobytes())==r['tetSHA'];p=(P/(stem+'-exact.json.gz')).read_bytes();assert H(p)==r['exactCoordinatesGzipSHA'];raw=gzip.decompress(p);assert H(raw)==r['exactCoordinatesDecodedSHA'];coords=X0+[tuple(Q(v)for v in q)for q in json.loads(raw)];assert len(coords)==len(a['source']);idx=np.argsort(a['parent'],kind='stable');bounds=np.searchsorted(a['parent'][idx],np.arange(len(F0)+1));holder.update({'a':a,'r':r,'coords':coords,'idx':idx,'bounds':bounds,'faces':a['faces']})
A=a4['a'];B=a8['a'];assert np.array_equal(A['origin'],z['lo'])and np.array_equal(A['sourceShape'],z['n'])
# All distinct fine tetra vertices are inside a single coarse Freudenthal
# simplex. Use integer doubled coordinates, no numerical tolerance.
tk,inv=np.unique(A['tet'],axis=0,return_inverse=True);assert (tk>=0).all()
orders=np.array(np.unravel_index(tk[:,3],(3,3,3))).T
assert np.all(np.sort(orders,axis=1)==np.arange(3))
v=np.repeat(tk[:,:3,None].transpose(0,2,1),4,axis=1)
for j in range(3):
 v[:,j+1:,:]+=np.eye(3,dtype=int)[orders[:,j]][:,None,:]
# coarse-relative doubled positions: each fine cell step is 4 and coarse 8.
shift=np.rint((A['origin']-B['origin'])/4).astype(int);assert np.array_equal(B['origin']+4*shift,A['origin']);V=v+shift
# Centroid determines coarse cell and ordering; all vertex bounds and
# ordering must be exactly satisfied (closed tetra).
cell=(V.sum(1)//8);u=V-2*cell[:,None,:];assert (u>=0).all()and(u<=2).all()
order=np.argsort(-u.sum(1),axis=1,kind='stable');qq=np.take_along_axis(u,order[:,None,:],axis=2);assert (qq[:,:,:-1]>=qq[:,:,1:]).all()
ids=np.ravel_multi_index(v.transpose(2,0,1),tuple(z['n']));touch=np.isin(ids,patch).any(1)[inv];fine=np.zeros(len(F0),bool);fine[A['parent'][touch]]=True
print('fine parents',int(fine.sum()),'fine source children',int(fine[A['parent']].sum()),'coarse children',int((~fine[B['parent']]).sum()),flush=True)
# Original edge registry. Fine edge cuts are exact, coarse cuts subset.
# Only coarse parents touching a fine parent require added edge points.
e2p=defaultdict(list)
for fid,ids0 in enumerate(F0):
 for a,b in zip(ids0,np.roll(ids0,-1)):e2p[tuple(sorted((int(a),int(b))))].append(fid)
assert all(len(v)==2 for v in e2p.values());mixed={e for e,v in e2p.items()if fine[v[0]]!=fine[v[1]]};mixedBy=defaultdict(list);mixedAllBy=defaultdict(list)
for e in mixed:
 for f in e2p[e]:
  mixedAllBy[f].append(e)
  if not fine[f]:mixedBy[f].append(e)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,t):return tuple(x*t for x in a)
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(a,b,c):return cross(sub(b,a),sub(c,a))
def between(q,a,b):
 d=sub(b,a);ax=next(i for i in range(3)if d[i]);t=(q[ax]-a[ax])/d[ax]
 return 0<=t<=1 and add(a,scale(d,t))==q
def edge_points(e,h,origin,n):
 a,b=[X0[i]for i in e];lo=tuple(Q(float(x))for x in origin);d=sub(b,a);ta=tuple((a[k]-lo[k])/h for k in range(3));tb=tuple((b[k]-lo[k])/h for k in range(3));cuts={Q(0),Q(1)}
 v0=[*ta,ta[0]-ta[1],ta[0]-ta[2],ta[1]-ta[2]];v1=[*tb,tb[0]-tb[1],tb[0]-tb[2],tb[1]-tb[2]]
 for ax,(x,y) in enumerate(zip(v0,v1)):
  if x==y:continue
  for k in range(int(min(x,y)//1)+1,int(max(x,y)//1)+1):
   t=(k-x)/(y-x)
   if 0<t<1:
    q=add(a,scale(d,t))
    if all(lo[l]<=q[l]<=lo[l]+h*(int(n[l])-1)for l in range(3)):cuts.add(t)
 return {add(a,scale(d,t))for t in cuts}
edgeFine={}
for e in mixed:
 c=edge_points(e,Q(8),B['origin'],B['sourceShape']);f=edge_points(e,Q(4),A['origin'],A['sourceShape']);assert c<=f;edgeFine[e]=f-c
# Stable source topology: preserve original vertex IDs, canonicalize
# newly inserted original-edge vertices by endpoint IDs not coordinate alone.
coords=X0.copy();edgeMap={};interior={};cache={};faces=[];parents=[];level=[];changed=0;inserted=0
def get(q,fid,ids0):
 for j,i in enumerate(ids0):
  if q==X0[i]:return int(i)
 for i,j in zip(ids0,np.roll(ids0,-1)):
  if between(q,X0[i],X0[j]):
   key=(min(int(i),int(j)),max(int(i),int(j)),q)
   if key not in edgeMap:edgeMap[key]=len(coords);coords.append(q)
   return edgeMap[key]
 key=(fid,q)
 if key not in interior:interior[key]=len(coords);coords.append(q)
 return interior[key]
def vertex(i,fi,fid,ids0,c):
 if i<N0:return int(i)
 key=(fi,int(i))
 if key not in cache:
  # Existing partition vertex IDs already encode exact source-edge and
  # parent-interior sharing within this level. Cross-level merging is
  # needed only on a mixed original edge; no unrelated sheet merges.
  q=c[i];es=mixedAllBy.get(fid,[])
  if any(between(q,X0[e[0]],X0[e[1]])for e in es):cache[key]=get(q,fid,ids0)
  else:cache[key]=len(coords);coords.append(q)
 return cache[key]
for fid,ids0 in enumerate(F0):
 Hn=a4 if fine[fid]else a8;fi=4 if fine[fid]else 8;a=Hn['a'];cs=Hn['coords'];ix=Hn['idx'][Hn['bounds'][fid]:Hn['bounds'][fid+1]];ed=mixedBy.get(fid,[])
 for child in Hn['faces'][ix]:
  old=[vertex(int(i),fi,fid,ids0,cs)for i in child]
  if not ed:
   faces.append(old);parents.append(fid);level.append(fi);continue
  poly=[]
  for i,j in zip(old,old[1:]+old[:1]):
   poly.append(i);q0,q1=coords[i],coords[j];d=sub(q1,q0);extra=[]
   for e in ed:
    if not edgeFine[e]:continue
    if between(q0,X0[e[0]],X0[e[1]])and between(q1,X0[e[0]],X0[e[1]]):
     ax=next(k for k in range(3)if d[k])
     for p in edgeFine[e]:
      if p!=q0 and p!=q1 and between(p,q0,q1):extra.append(((p[ax]-q0[ax])/d[ax],get(p,fid,ids0)))
   extra=sorted(set(extra));poly.extend(i for _,i in extra);inserted+=len(extra)
  if len(poly)==3:
   faces.append(poly);parents.append(fid);level.append(fi);continue
  # Fan centroid is strictly interior to the old triangle, preserves each
  # boundary segment, exact orientation and exact total area vector.
  changed+=1;cent=tuple(sum(coords[i][k]for i in old)/3 for k in range(3));cidx=get(cent,fid,ids0);vec=area(*(coords[i]for i in old));total=(Q(0),)*3
  for i,j in zip(poly,poly[1:]+poly[:1]):
   av=area(coords[i],coords[j],cent);assert any(av) and sum(a*b for a,b in zip(av,vec))>0;total=add(total,av);faces.append([i,j,cidx]);parents.append(fid);level.append(fi)
  assert total==vec
 if fid%5000==0:print('parents',fid,'vertices',len(coords),'children',len(faces),flush=True)
F=np.asarray(faces,'<u4');par=np.asarray(parents,'<u4');lv=np.asarray(level,'u1');assert len(np.unique(par))==len(F0)and coords[:N0]==X0
E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
# Every original face's selected partition preserves area, and every
# changed coarse child independently proved exact equality above.
src=np.array([[float(v)for v in p]for p in coords],'<f8');np.savez_compressed(O/'source.npz',sourceMm=src,faces=F,parents=par,levels=lv)
p=(O/'new-exact.json.gz');p.write_bytes(gzip.compress(json.dumps([[str(v)for v in q]for q in coords[N0:]],separators=(',',':')).encode(),mtime=0))
out={'scope':__doc__,'tag':tag,'originalParents':len(F0),'sourceVertices':N0,'fineParents':int(fine.sum()),'mixedOriginalEdges':len(mixed),'boundarySubdividedCoarseChildren':changed,'boundaryInsertedVertices':inserted,'hybridVertices':len(coords),'hybridFaces':len(F),'fullH4Faces':len(A['faces']),'fullH8Faces':len(B['faces']),'reductionPercentVsH4':100*(1-len(F)/len(A['faces'])),'uniqueFineTetraNestedExact':len(tk),'originalParentCoverage':len(np.unique(par)),'allEdgeIncidence2':True,'allAreaConservedExact':True,'sourceSHA':H(orig.tobytes()),'originalFacesSHA':H(F0.tobytes()),'sourceMmSHA':H(src.tobytes()),'facesSHA':H(F.tobytes()),'parentsSHA':H(par.tobytes()),'levelsSHA':H(lv.tobytes()),'coordsGzipSHA':H(p.read_bytes()),'arraySHA':H((O/'source.npz').read_bytes()),'seconds':time.time()-ts,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
