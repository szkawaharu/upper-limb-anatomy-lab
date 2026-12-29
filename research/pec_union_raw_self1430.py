"""VTK-backed exact parent-plane provenance of four union-material sliver vertices.
No geometry mutation. Source raw and derived-rest references are separate."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools
from fractions import Fraction as Q
from scipy.spatial import cKDTree
O=P('test-results/v077-union-raw-self1430');O.mkdir(parents=True,exist_ok=True)
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
H=lambda b:hashlib.sha256(b).hexdigest();file=folder('rawunion')/'raw-principal-union.npz';assert H(file.read_bytes())=='632c07d01df32c4ffc6da19b40ba6d94194d1ee7b06ef6f8508eec0abb6a35a0';q=np.load(file);v0=q['positionsMm'];V,vm=np.unique(v0,axis=0,return_inverse=True);F=vm[q['faces']];region=q['region'];parent=q['originalFace'];W=V;src=np.arange(len(V))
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

R=P('research');s=(R/'procedural_pair_audit0700.py').read_text();exec(compile(s[:s.index("D=P('recovery1229-0700')")],'pair helper','exec'))
hits,unc,_=enumerate_pairs(V[F],V[F],F,F,True)
print('UNION_RAW_SELF_COUNTS',json.dumps({'hits':len(hits),'uncertain':len(unc)}),flush=True)
s=(R/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('tuple(Q.from_float(float(x)) for x in v)','tuple(x if isinstance(x,Q) else Q.from_float(float(x)) for x in v)');exec(compile(s,'exact classification','exec'))
cache={};details={}
def reconstruct(i):
 i=int(i)
 if i in cache:return cache[i]
 x0=qr(W[i]);labels=sorted({(int(region[j]),int(parent[j]))for j in np.flatnonzero((F==i).any(1))});polys=[data[g]['raw'][data[g]['faces'][f]]for g,f in labels];pl=[plane(z)for z in polys]
 def valid(a):return all(planeResidual(a,p)==0 for p in pl)and all(min(baryExact(a,z))>=0 for z in polys)
 cand={}
 for d in data:
  ds,j=cKDTree(d['raw']).query(W[i])
  if ds<1e-10:
   a=qr(d['raw'][j])
   if valid(a):cand[a]='sourceVertex'
 for j,k,l in itertools.combinations(range(len(pl)),3):
  a=solve(pl[j],pl[k],pl[l])
  if a is not None and valid(a):cand.setdefault(a,'threePlanes')
 if not cand:
  ax=[(tuple(Q(int(k==j))for k in range(3)),x0[j])for j in range(3)]
  for a,b in itertools.combinations(pl,2):
   for c in ax:
    z=solve(a,b,c)
    if z is not None and valid(z):cand.setdefault(z,'twoPlanesAndCoordinate')
  if not cand:
   for a in pl:
    for b,c in itertools.combinations(ax,2):
     z=solve(a,b,c)
     if z is not None and valid(z):cand.setdefault(z,'onePlaneAndCoordinates')
 if not cand:
  cache[i]=None;details[i]={'node':i,'kind':'unresolved','parents':labels};return None
 z=min(cand,key=lambda a:np.linalg.norm(np.array([float(v)for v in a])-W[i]));d=float(np.linalg.norm(np.array([float(v)for v in z])-W[i]));cache[i]=z if d<1e-8 else None;details[i]={'node':i,'kind':cand[z],'distanceMm':d,'parents':labels,'exactPoint':[str(v)for v in z]};return cache[i]
rows=[]
for a,b in sorted(hits|unc):
 fa=F[a];fb=F[b];t0,l=classify(V[fa],V[fb]);x=[reconstruct(i)for i in fa];y=[reconstruct(i)for i in fb]
 row={'faces':[int(a),int(b)],'regions':[int(region[a]),int(region[b])],'parents':[int(parent[a]),int(parent[b])],'storedFloatExactType':t0,'storedMeasure':float(l**Q(1,2))if l else 0.,'reconstructedAll':all(z is not None for z in x+y)}
 if row['reconstructedAll']:
  kind,m=classify(x,y);row['exactParentType']=kind;row['exactParentMeasure']=float(m**Q(1,2))if m else 0.;row['allUniqueParentProvenance']=all(details[int(i)]['kind']in ('sourceVertex','threePlanes')for i in [*fa,*fb])
 rows.append(row)
print('UNION_RAW_SELF_EXACT',json.dumps(rows),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':'exact source plane contact diagnostic only, no release','rows':rows,'nodes':list(details.values()),'releaseReady':False},indent=2))
