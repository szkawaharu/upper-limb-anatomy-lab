"""Source contact-conforming subdivision of exact original-point witnesses.
All 172 source contacts are edge-edge interiors. Insert every exact contact
coordinate into both crossing edges, propagating across adjacent source
faces. Distinct sheets retain separate indices but the same exact source
point and identical mapped Float32 position. No source face or owner moves."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,itertools
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict,Counter
D=Path('../../work1300/contact');D.mkdir(parents=True,exist_ok=True);R=Path('../../work1300/results');B=Path('../../work1230/rounded');P=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
q=np.load(B/'compact-common-partition1200.npz');F=q['faces'];parent=q['parent'];tet=q['tet'];used=q['used'];X=q['source'];n=json.load(open(B/'common-source-partition1200.json'))['sourceVertices'];oldrec=json.load(open(B/'common-source-partition1200.json'));fullN=n+oldrec['newVertices'];oldnew=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()))
@lru_cache(None)
def src0(i):
 j=int(used[i]);return tuple(Q.from_float(float(c))for c in X[j])if j<n else tuple(Q(c)*S for c in oldnew[j-n])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sc(a,s):return tuple(x*s for x in a)
def cross(a,b):return(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def area(a,b,c):return cross(sub(b,a),sub(c,a))
def tpoint(a,b,p):
 v=sub(b,a);k=next(i for i in range(3)if v[i]);t=(p[k]-a[k])/v[k];assert 0<t<1 and add(a,sc(v,t))==p;return t
feat=json.load(open(R/'point-feature1300.json'));assert feat['featurePairs']=={'edge/edge':172}
edges=defaultdict(set)
for z in feat['rows']:
 p=tuple(Q(c)for c in z['pointModelExact'])
 for k,name in enumerate(['A','B']):
  f=F[z['child'][k]];j=z['featureIndex'+name];a,b=map(int,(f[j],f[(j+1)%3]));edge=tuple(sorted((a,b)));assert z['feature'+name]=='edge';tpoint(src0(edge[0]),src0(edge[1]),p);edges[edge].add(p)
edgepts={};coords=[]
for e,ps in sorted(edges.items()):
 pts=sorted(ps,key=lambda p:tpoint(src0(e[0]),src0(e[1]),p));row=[]
 for p in pts:row.append(len(X)+len(coords));coords.append(p)
 edgepts[e]=row
def src(i):return src0(i)if int(i)<len(X)else coords[int(i)-len(X)]
@lru_cache(None)
def exactly_map(mode,p):
 g=grids[mode];lo=h0[mode];h=step[mode];nn=shape[mode];hi=tuple(lo[j]+h*(nn[j]-1)for j in range(3));z=tuple(x/S for x in p)
 if any(z[j]<lo[j]or z[j]>hi[j]for j in range(3)):return p
 k=tuple(min(nn[j]-2,int((z[j]-lo[j])//h))for j in range(3));u=[(z[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda a:-u[a]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(x>=0 for x in w)and sum(w)==1
 a=list(k);b=a.copy();b[o[0]]+=1;c=b.copy();c[o[1]]+=1;d=[k[j]+1 for j in range(3)];N=[tuple(Q.from_float(float(x))for x in g[tuple(i)])for i in [a,b,c,d]]
 return tuple(sum(w[i]*N[i][j]for i in range(4))*S for j in range(3))
def f32(q):
 z=np.float32(float(q));a=Q.from_float(float(z))
 if a==q:return z
 b=np.nextafter(z,np.float32(np.inf if a<q else -np.inf),dtype=np.float32);c=Q.from_float(float(b));da,db=abs(q-a),abs(q-c)
 return b if db<da or (db==da and int(b.view(np.uint32))%2==0)else z
modes=['fixed','slide'];grids={};h0={};step={};shape={}
actual={};newExact={};newF32={}
for mode in modes:
 g=np.load(Path('../../work1230/results')/f'constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');grids[mode]=g['mapped'];h0[mode]=tuple(Q.from_float(float(x))for x in g['origin']);step[mode]=Q.from_float(float(g['step']));shape[mode]=tuple(map(int,g['sourceShape']))
 old=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);assert len(old)==len(X);mp=[exactly_map(mode,p)for p in coords];newExact[mode]=np.array([[float(v/S)for v in p]for p in mp]);newF32[mode]=np.array([[f32(v)for v in p]for p in mp],dtype='<f4');actual[mode]=np.r_[old,newF32[mode]]
# Identical exact contact coordinate -> identical actual mapped Float32
# positions in both sheets, even though indices remain distinct.
co=defaultdict(list)
for i,p in enumerate(coords):co[p].append(i)
assert all(len(ids)>=2 for ids in co.values())
for mode in modes:
 assert all(np.all(newF32[mode][ids]==newF32[mode][ids[0]])for ids in co.values())
# exact source and mapped real values for all existing compact vertices
oldDiag={mode:np.load(B/f'conforming-common-{mode}1200-diagnostic.npz')for mode in modes}
sourceAppend=np.array([[float(x/S)for x in p]for p in coords]);source64=np.r_[oldDiag['fixed']['source64'][used],sourceAppend]
N=lambda x:np.linalg.norm(x,axis=-1)
def quality(i,j,k):
 a=source64[[i,j,k]];u=a[1]-a[0];v=a[2]-a[0];l=N(u);d=np.dot(v,u/l);hh=N(np.cross(u,v))/l
 if hh==0:return (-1,0.)
 e=N(a-a[[1,2,0]]);small=float('inf');bad=0
 for mode in modes:
  b=actual[mode][[i,j,k]].astype(float)/float(S);er=N(b-b[[1,2,0]])/e;ar=N(np.cross(b[1]-b[0],b[2]-b[0]))/(l*hh);J=np.stack([(b[1]-b[0])/l,(b[2]-b[0]-d*(b[1]-b[0])/l)/hh],1);sv=np.linalg.svd(J,compute_uv=False)
  bad+=int((er<.5).any()or(er>2).any()or ar<.5 or ar>2 or sv[0]>2 or sv[1]<.5);small=min(small,hh,ar)
 return (-bad,small)
def tri(poly):
 if len(poly)==3:return [tuple(poly)]
 loop=list(poly);total=(Q(0),)*3
 for j in range(1,len(loop)-1):total=add(total,area(src(loop[0]),src(loop[j]),src(loop[j+1])))
 out=[]
 while len(loop)>3:
  ears=[]
  for j,b in enumerate(loop):
   a,c=loop[j-1],loop[(j+1)%len(loop)];v=area(src(a),src(b),src(c))
   if not any(v)or v==total:continue
   ears.append((quality(a,b,c),j,(a,b,c),v))
  assert ears,(poly,loop)
  _,j,t,v=max(ears,key=lambda z:(z[0],-z[1]));out.append(t);total=sub(total,v);del loop[j]
 assert area(*(src(x)for x in loop))==total;out.append(tuple(loop));return out
FF=[];PP=[];TT=[];cut=0;maxChild=0;usedEdges=Counter()
for i,face in enumerate(F):
 poly=[];marked=False
 for j in range(3):
  a,b=map(int,(face[j],face[(j+1)%3]));e=tuple(sorted((a,b)));poly.append(a)
  if e in edgepts:
   s=edgepts[e]if a<b else edgepts[e][::-1];poly.extend(s);marked=True;usedEdges[e]+=1
 if not marked:
  FF.append(tuple(map(int,face)));PP.append(int(parent[i]));TT.append(tuple(tet[i]));continue
 t=tri(poly);a=area(*(src(int(j))for j in face));b=(Q(0),)*3;E=Counter()
 for f in t:
  b=add(b,area(*(src(j)for j in f)));assert len(set(f))==3
  for k in range(3):E[tuple(sorted((f[k],f[(k+1)%3])))]+=1
 assert a==b
 expected={tuple(sorted((poly[k],poly[(k+1)%len(poly)])))for k in range(len(poly))}
 assert {v for v,c in E.items()if c==1}==expected and all(c in [1,2]for c in E.values())
 FF.extend(t);PP.extend([int(parent[i])]*len(t));TT.extend([tuple(tet[i])]*len(t));cut+=1;maxChild=max(maxChild,len(t))
assert set(usedEdges)==set(edgepts) and all(v==2 for v in usedEdges.values()),'source closed-sheet edge consistency'
F2=np.asarray(FF,dtype='<u4');p2=np.asarray(PP,dtype='<u4');t2=np.asarray(TT,dtype='<i4');used2=np.r_[used,np.arange(fullN,fullN+len(coords))];sourceAppend32=np.array([[f32(c)for c in p]for p in coords],dtype='<f4');X2=np.r_[X,sourceAppend32]
np.savez_compressed(D/'compact-common-partition1200.npz',source=X2,faces=F2,parent=p2,tet=t2,used=used2,origin=q['origin'],step=q['step'],sourceShape=q['sourceShape'])
# Extend exact rational source list with new per-edge points. These are
# compact-only added coordinates; original full partition remains in B.
exact=oldnew+[[str(x/S)for x in p]for p in coords];gz=gzip.compress(json.dumps(exact,separators=(',',':')).encode(),mtime=0);(D/'common-source-partition1200-exact.json.gz').write_bytes(gz)
rec={**oldrec,'scope':'Original exact full partition plus additional compact contact-conforming edge coordinates; full partition file remains separate.','newVertices':len(exact),'exactCoordinatesGzipSHA':H(gz),'exactCoordinatesDecodedSHA':H(gzip.decompress(gz))};(D/'common-source-partition1200.json').write_text(json.dumps(rec,indent=2))
report={'scope':__doc__,'originalVertices':n,'inputVertices':len(X),'outputVertices':len(X2),'inputFaces':len(F),'outputFaces':len(F2),'sourceContactWitnesses':len(feat['rows']),'distinctSourceContactPoints':len(co),'sourceEdgesSplit':len(edgepts),'affectedOriginalChildFaces':cut,'maxChildren':maxChild,'newVertices':len(coords),'allEdgeIncidenceTwo':True,'exactAreaAndBoundaryEveryOptimizedGroup':True,'parentsCoverage':int(np.unique(p2).size),'facesSHA':H(F2.tobytes()),'parentSHA':H(p2.tobytes()),'usedSHA':H(used2.tobytes()),'releaseReady':False}
(D/'compact-common-partition1200.json').write_text(json.dumps(report,indent=2))
for mode in modes:
 old=oldDiag[mode];v=actual[mode];(D/f'compact-common-{mode}1200.f32').write_bytes(v.tobytes())
 np.savez_compressed(D/f'conforming-common-{mode}1200-diagnostic.npz',source64=np.r_[old['source64'],sourceAppend],mapped64=np.r_[old['mapped64'],newExact[mode]],sourceRound=np.r_[old['sourceRound'],sourceAppend32])
print(report,flush=True)
