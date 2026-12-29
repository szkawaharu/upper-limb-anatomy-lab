"""Exact parent-plane provenance of four union-material sliver vertices.
No geometry mutation. Source raw and derived-rest references are separate."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools
from fractions import Fraction as Q
from scipy.spatial import cKDTree
O=P('test-results/v077-union-locked-quality1430');O.mkdir(parents=True,exist_ok=True)
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
H=lambda b:hashlib.sha256(b).hexdigest();D=folder('quality');re=json.load(open(D/'receipt.json'));file=D/'interior-quality-candidate.npz';assert H(file.read_bytes())==re['candidateSha']
q=np.load(file);W=q['nodesMm'];src=q['sourceVertexIndices'];F=q['originalFaces'];region=q['sourceFaceRegion'];parent=q['parentFace'];pins=q['originalPinIndices'];V=W[src]
names=['v60PecStern','v60PecAbd','v60PecClav'];A=folder('raw');data=[]
def signedVolume(V,F):
 z=V-V.mean(0);return np.einsum('ij,ij->i',z[F[:,0]],np.cross(z[F[:,1]],z[F[:,2]])).sum()/6
for k in names:
 z=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':
  m=np.load(A/k/'component0-exact-tets.npz');idx=np.arange(len(z['positionsMm']))
 else:
  m=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')).rglob('quality-exact-tets.npz')));idx=m['rawMajorIndices']
 R=z['positionsMm'][idx];D=m['nodesMm'][m['boundaryIndices']]
 remap=np.full(len(z['positionsMm']),-1,int);remap[idx]=np.arange(len(idx));G=remap[z['faces'][np.isin(z['faces'],idx).all(1)]]
 if signedVolume(D,G)<0:G=G[:,[0,2,1]]
 assert (G>=0).all()
 data.append({'raw':R,'derived':D,'faces':G,'rawIndices':idx})
def qr(x):return tuple(Q(float(v))for v in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,s):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def det3(a,b,c):return dot(a,cross(b,c))
def plane(poly):
 a,b,c=map(qr,poly);n=cross(sub(b,a),sub(c,a));return n,dot(n,a)
def solve(a,b,c):
 n,i=a;m,j=b;l,k=c;den=det3(n,m,l)
 if den==0:return None
 x=mul(add(add(mul(cross(m,l),i),mul(cross(l,n),j)),mul(cross(n,m),k)),1/den);return x
def planeResidual(x,p):
 n,b=p;return dot(n,x)-b
def baryExact(x,tri):
 a,b,c=map(qr,tri);n=cross(sub(b,a),sub(c,a));dn=dot(n,n)
 return (1-dot(cross(sub(x,a),sub(c,a)),n)/dn-dot(cross(sub(b,a),sub(x,a)),n)/dn,dot(cross(sub(x,a),sub(c,a)),n)/dn,dot(cross(sub(b,a),sub(x,a)),n)/dn)
def floatingDist(x,p):
 n,b=p;n0=np.array(list(map(float,n)));return float(abs(float(planeResidual(x,p)))/np.linalg.norm(n0))

E=q['elements'];A0=W[np.sort(E,axis=1)];cv=[]
for j in range(4):
 m=np.stack([A0[:,k]-A0[:,j]for k in range(4)if k!=j],axis=2);cv.append(np.linalg.cond(m))
cond=np.max(cv,axis=0);allFaces=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(allFaces,axis=0,return_counts=True);bd=np.unique(u[c==1]);lock=np.union1d(bd,pins);ids=np.flatnonzero((cond>1e4)&np.isin(E,lock).all(1));nodes=np.unique(E[ids])
print('LOCKED_QUALITY_INPUT',json.dumps({'badTotal':int((cond>1e4).sum()),'allLockedBad':len(ids),'uniqueNodes':len(nodes),'maxCondition':float(cond[ids].max())}),flush=True)
typ='derived';rawTrees=[cKDTree(d[typ])for d in data];unionIndex={int(j):i for i,j in enumerate(src)}
# Four known split nodes are exact affine points of source edges.
edgeBindings={30615:(4675,5789,Q('1268521591018040/1486295988253079')),30616:(4975,6131,Q('567671871710051/635957418131456')),30617:(17859,17894,Q('107308806732731/140737488355328')),30618:(28215,28675,Q('16832627178719/32271681401347'))}
axes=[((Q(1),Q(0),Q(0)),None),((Q(0),Q(1),Q(0)),None),((Q(0),Q(0),Q(1)),None)]
cache={};details={}
def obtain(i):
 i=int(i)
 if i in cache:return cache[i]
 x0=qr(W[i]);labelSet=[]
 if i in unionIndex:
  si=unionIndex[i];incident=np.flatnonzero((F==si).any(1));labelSet=sorted({(int(region[j]),int(parent[j]))for j in incident})
 if i in edgeBindings:
  a,b,t=edgeBindings[i];aa,bb=obtain(a),obtain(b)
  if aa is not None and bb is not None:
   z=add(mul(aa,1-t),mul(bb,t));cache[i]=z;details[i]={'node':i,'kind':'exactEdgeParameter','distanceMm':float(np.linalg.norm(np.array([float(x)for x in z])-W[i]))};return z
 P0=[data[g][typ][data[g]['faces'][f]]for g,f in labelSet];planes=[plane(z)for z in P0];original=[]
 for g,z in enumerate(data):
  ds,j=rawTrees[g].query(W[i])
  if ds<1e-10:original.append(qr(z[typ][j]))
 if not planes:
  if x0 in original:
   cache[i]=x0;details[i]={'node':i,'kind':'exactOriginalInteriorPin','distanceMm':0.0};return x0
  cache[i]=None;details[i]={'node':i,'kind':'unresolvedNoParent','fixed':bool(i in pins)};return None
 def valid(a):
  return all(planeResidual(a,p)==0 for p in planes)and all(min(baryExact(a,z))>=0 for z in P0)
 cand={}
 for a in original:
  if valid(a):cand[a]='exactSourceVertex'
 for j,k,l in itertools.combinations(range(len(planes)),3):
  a=solve(planes[j],planes[k],planes[l])
  if a is not None and valid(a):cand.setdefault(a,'uniqueThreePlanes')
 # For plane-rank <3, record a virtual exact point constrained by stored
 # coordinate(s). These are not original vertices and are a diagnostic.
 if not cand:
  ax=[(n,x0[j])for j,(n,_)in enumerate(axes)]
  for a,b in itertools.combinations(planes,2):
   for c in ax:
    x=solve(a,b,c)
    if x is not None and valid(x):cand.setdefault(x,'twoPlanesAndCoordinate')
  if not cand:
   for a in planes:
    for b,c in itertools.combinations(ax,2):
     x=solve(a,b,c)
     if x is not None and valid(x):cand.setdefault(x,'onePlaneAndCoordinates')
 if not cand:
  cache[i]=None;details[i]={'node':i,'kind':'unresolved','parents':labelSet,'fixed':bool(i in pins),'maxStoredPlaneErrorMm':max(floatingDist(x0,p)for p in planes)};return None
 good=sorted(cand,key=lambda x:float(np.linalg.norm(np.array([float(z)for z in x])-W[i])));z=good[0];delta=float(np.linalg.norm(np.array([float(x)for x in z])-W[i]))
 if delta>1e-8 or (i in pins and z!=x0):
  cache[i]=None;details[i]={'node':i,'kind':'notAcceptedSourceDistanceOrPin','distanceMm':delta,'fixed':bool(i in pins)};return None
 cache[i]=z;details[i]={'node':i,'kind':cand[z],'distanceMm':delta,'fixed':bool(i in pins),'parents':labelSet,'exactPoint':[str(x)for x in z]};return z
rows=[]
for i in ids:
 t=E[i];X=[obtain(j)for j in t];old=[qr(W[j])for j in t];a,b,c,d=old;d0=det3(sub(b,a),sub(c,a),sub(d,a));z={'tet':int(i),'nodes':t.tolist(),'storedExactVolumeMm3':float(abs(d0)/6),'condition':float(cond[i]),'allReconstructed':all(x is not None for x in X)}
 if z['allReconstructed']:
  a,b,c,d=X;dv=det3(sub(b,a),sub(c,a),sub(d,a));z.update({'reconstructedExactZero':dv==0,'reconstructedExactVolumeMm3':float(abs(dv)/6),'signSame':bool(d0*dv>0),'allUniqueOrOriginal':all(details[int(j)]['kind']in ('exactSourceVertex','exactOriginalInteriorPin','uniqueThreePlanes','exactEdgeParameter')for j in t)})
 rows.append(z)
summary={'lockedBad':len(ids),'reconstructedAll':sum(x['allReconstructed']for x in rows),'reconstructedExactZero':sum(x.get('reconstructedExactZero',False)for x in rows),'reconstructedZeroWithUniqueProvenance':sum(x.get('reconstructedExactZero',False)and x.get('allUniqueOrOriginal',False)for x in rows),'reconstructedNonZero':sum(x['allReconstructed']and not x.get('reconstructedExactZero',False)for x in rows),'nodesByKind':dict(__import__('collections').Counter(x['kind']for x in details.values())),'maxRecoveredDistanceMm':max((x.get('distanceMm',0)for x in details.values()),default=0)}
print('LOCKED_QUALITY_PROVENANCE',json.dumps(summary),flush=True);print('LOCKED_QUALITY_TETS',json.dumps(rows),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':'diagnostic; no source nodes moved; exact zero requires unique provenance','summary':summary,'rows':rows,'nodes':list(details.values()),'releaseReady':False},indent=2))
