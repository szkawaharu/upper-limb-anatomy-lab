"""Independent boundary subdivision and carved material audit. Every original
surface triangle, position and fixed node is retained as the source reference.
Candidate exact geometry equivalence is different from identical connectivity."""
from pathlib import Path as P
import numpy as np,json,hashlib
from fractions import Fraction as Q
O=P('test-results/v077-pec-union-overlay1400');O.mkdir(parents=True,exist_ok=True)
f=next(P('/tmp/cell1400').rglob('verifiedHolesQuality-cell-diagnostic.npz'))
H=lambda b:hashlib.sha256(b).hexdigest()
assert H(f.read_bytes())=='0546cfa4c5805d4d6be6ff76ce4803fe2b84734b79e7322f01b564affc0a3e62'
q=np.load(f);W=q['nodesMm'];E=q['elements'];keep=q['keepCandidate'];src=q['sourceVertexIndices'];F=q['originalFaces'];reg=q['sourceFaceRegion'];par=q['parentFace'];pins=q['originalPinIndices'];V=W[src];T=E[keep]
def tf(e):
 a=np.sort(e[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u,c=np.unique(a,axis=0,return_counts=True);return u[c==1],c
B,C=tf(T);bf=set(map(tuple,B));I=np.sort(src[F],axis=1);ex=set(map(tuple,I));missing=np.flatnonzero([tuple(x)not in bf for x in I]);new=np.array(sorted(bf-ex),int)
assert len(missing)==8 and len(new)==16
def cross2(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def qr(x):return tuple(Q(float(v))for v in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def exactContains(pa,pb):
 a,b,c=map(qr,pa);n=cross(sub(b,a),sub(c,a));k=max(range(3),key=lambda i:abs(n[i]));assert n[k]!=0
 aa,bb,cc=[tuple(x[i]for i in range(3)if i!=k)for x in [a,b,c]];den=cross2(aa,bb,cc);assert den!=0
 bary=[];coplanar=True
 for p in map(qr,pb):
  coplanar &= dot(n,sub(p,a))==0
  pp=tuple(p[i]for i in range(3)if i!=k)
  b0=cross2(pp,bb,cc)/den;b1=cross2(aa,pp,cc)/den;b2=cross2(aa,bb,pp)/den
  bary.append((b0,b1,b2))
 return coplanar,all(min(x)>=0 for x in bary),bary,k
def planeBary(pa,pb):
 a,b,c=pa;n=np.cross(b-a,c-a);nl=np.linalg.norm(n);diff=pb-a;den=nl**2
 u=np.einsum('ij,j->i',np.cross(diff,c-a),n)/den
 v=np.einsum('ij,j->i',np.cross(b-a,diff),n)/den
 return float(np.abs(diff@n/nl).max()),float(np.minimum.reduce([u,v,1-u-v]).min())
def area(a):return np.linalg.norm(np.cross(a[1]-a[0],a[2]-a[0]))/2
from shapely.geometry import Polygon
from shapely.ops import unary_union
assign={int(i):[] for i in missing};rows=[]
for j,ids in enumerate(new):
 child=W[ids];matches=[]
 for i in missing:
  parent=V[F[i]];err,bary=planeBary(parent,child)
  if err<1e-10 and bary>=-1e-10:
   cp,inside,bb,k=exactContains(parent,child);matches.append({'parent':int(i),'planeErrorMm':err,'minimumBary':bary,'exactCoplanar':bool(cp),'exactInside':bool(inside),'exactBarycentric':[[str(x)for x in v]for v in bb]})
   assign[int(i)].append(j)
 rows.append({'newFaceIndex':j,'nodeIds':ids.tolist(),'matches':matches,'areaMm2':float(area(child)),'newNodeCount':int((~np.isin(ids,src)).sum())})
parents=[]
for i in missing:
 base=V[F[i]];n=np.cross(base[1]-base[0],base[2]-base[0]);k=int(np.argmax(abs(n)));cols=[j for j in range(3)if j!=k];a=Polygon(base[:,cols]);children=[Polygon(W[new[j]][:,cols])for j in assign[int(i)]]
 union=unary_union(children)
 parents.append({'oldFace':int(i),'region':int(reg[i]),'sourceParentFace':int(par[i]),'children':assign[int(i)],'originalProjectedArea':float(a.area),'sumChildProjectedArea':sum(x.area for x in children),'unionProjectedArea':float(union.area),'symmetricDifferenceProjectedArea':float(union.symmetric_difference(a).area),'overlapProjectedArea':float(max(0,sum(x.area for x in children)-union.area))})
mapped=sum(len(x['matches'])==1 for x in rows);exact=sum(len(x['matches'])==1 and x['matches'][0]['exactCoplanar']and x['matches'][0]['exactInside'] for x in rows)
print('OVERLAY_RESULT',json.dumps({'missing':len(missing),'new':len(new),'newSingleParent':mapped,'newExactRationalParent':exact,'parents':parents,'children':rows}),flush=True)
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
def volume(A):
 m=np.stack([A[:,i]-A[:,0]for i in [1,2,3]],axis=2);return abs(np.linalg.det(m))/6,m
bary=np.vstack([np.full(4,.25),.15+.4*np.eye(4)])
removed=W[E[~keep]];p=np.einsum('ij,njk->nik',bary,removed).reshape(-1,3);wr=np.array([winding(x)for x in p]).reshape(-1,5)
vol,mat=volume(W[T]);cond=np.linalg.cond(mat);small=np.argsort(vol)[:20];wc=np.array([winding(x)for x in W[T[small]].mean(1)])
carve={'removedTets':len(removed),'removedSamples':len(p),'allSampleVoid':int((np.abs(wr)<1e-5).all(1).sum()),'maxAbsoluteRemovedWinding':float(abs(wr).max()),'smallest20':[{'tet':int(i),'volumeMm3':float(vol[i]),'condition':float(cond[i]),'centroidWinding':float(wc[j]),'boundaryNodeCount':int(np.isin(T[i],src).sum()),'fixedNodeCount':int(np.isin(T[i],pins).sum()),'nodeIds':T[i].tolist()}for j,i in enumerate(small)],'tooSmall':int((vol<=1e-12).sum()),'fixedNodesUsed':bool(np.isin(pins,np.unique(T)).all()),'originalBoundaryNodesUsed':bool(np.isin(src,np.unique(T)).all()),'nonmanifoldVolumeFaces':int((C>2).sum())}
print('CARVE_RECHECK',json.dumps(carve),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'boundaryParents':parents,'newFaces':rows,'carve':carve,'releaseReady':False},indent=2))
