"""Exact parent-plane provenance of four union-material sliver vertices.
No geometry mutation. Source raw and derived-rest references are separate."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools
from fractions import Fraction as Q
from scipy.spatial import cKDTree
O=P('test-results/v077-union-sliver-parent1430');O.mkdir(parents=True,exist_ok=True)
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
H=lambda b:hashlib.sha256(b).hexdigest();file=next(P('/tmp/cell').rglob('verifiedHolesQuality-cell-diagnostic.npz'));assert H(file.read_bytes())=='0546cfa4c5805d4d6be6ff76ce4803fe2b84734b79e7322f01b564affc0a3e62'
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
points=[27507,27462,27434,27459];out=[]
for typ in ['derived','raw']:
 rows=[];recovered=[]
 for i in points:
  si=int(np.flatnonzero(src==i)[0]);incident=np.flatnonzero((F==si).any(1));labels=sorted({(int(region[j]),int(parent[j]))for j in incident});x0=qr(W[i])
  P0=[data[g][typ][data[g]['faces'][f]]for g,f in labels];planes=[plane(z)for z in P0]
  original=[]
  for g,z in enumerate(data):
   ds,j=cKDTree(z[typ]).query(W[i])
   if ds<1e-10:original.append({'region':g,'sourceIndex':int(z['rawIndices'][j]),'exact':bool(ds==0),'distanceMm':float(ds),'coord':z[typ][j].tolist()})
  candidates={};independent=0
  # Candidate reconstructed exact source vertex if all implied planes agree.
  for z in original:
   a=qr(z['coord']);candidates[a]='sourceVertex'
  for j,k,l in itertools.combinations(range(len(planes)),3):
   a=solve(planes[j],planes[k],planes[l])
   if a is not None:independent+=1;candidates[a]='threePlanes'
  good=[];closest=[]
  for a,mode in candidates.items():
   resid=[planeResidual(a,p)for p in planes];allExact=all(x==0 for x in resid);bs=[baryExact(a,z)for z in P0];allIn=all(min(z)>=0 for z in bs)
   er=max(floatingDist(a,p)for p in planes)
   move=float(np.linalg.norm(np.array([float(x)for x in a])-W[i]));r={'mode':mode,'allPlanesExact':allExact,'allParentInsideExact':allIn,'maxPlaneErrorMm':er,'coordinateDistanceMm':move}
   if allExact and allIn:
    good.append((a,r))
   closest.append((move+er,r))
  closest.sort(key=lambda x:x[0]);recovered.append(good[0][0]if len(good)==1 else None)
  rows.append({'node':i,'fixed':bool(i in pins),'storedCoord':W[i].tolist(),'sourceVertexCandidates':original,'incidentParents':[{'region':g,'parent':f,'planeDistanceMm':floatingDist(x0,p),'exactPlane':planeResidual(x0,p)==0}for (g,f),p in zip(labels,planes)],'independentTriples':independent,'exactCandidates':len(good),'closestCandidates':[z for _,z in closest[:5]],'exactRecovered':[str(x)for x in good[0][0]]if len(good)==1 else None})
 if all(x is not None for x in recovered):
  a,b,c,d=recovered;dv=det3(sub(b,a),sub(c,a),sub(d,a));detReport={'exactDet':str(dv),'exactZero':dv==0,'absVolumeMm3':float(abs(dv)/6)}
 else:detReport=None
 row={'source':typ,'points':rows,'recoveredAll':all(x is not None for x in recovered),'exactReconstructedTetra':detReport};out.append(row);print('PARENT_PLANE_AUDIT',json.dumps(row),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
