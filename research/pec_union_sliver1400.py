"""Research-only: recover edge-based virtual boundary vertices and independently
test the residual tiny outside tetrahedron without moving any source node."""
from pathlib import Path as P
import numpy as np,json,hashlib
from fractions import Fraction as Q
from shapely.geometry import Polygon
from shapely.ops import unary_union
O=P('test-results/v077-pec-union-sliver1400');O.mkdir(parents=True,exist_ok=True)
f=next(P('/tmp/cell1400').rglob('verifiedHolesQuality-cell-diagnostic.npz'))
H=lambda b:hashlib.sha256(b).hexdigest();assert H(f.read_bytes())=='0546cfa4c5805d4d6be6ff76ce4803fe2b84734b79e7322f01b564affc0a3e62'
q=np.load(f);W=q['nodesMm'];E=q['elements'];keep=q['keepCandidate'];src=q['sourceVertexIndices'];F=q['originalFaces'];reg=q['sourceFaceRegion'];par=q['parentFace'];pins=q['originalPinIndices'];V=W[src];T=E[keep]
def faceRows(t):
 return np.sort(t[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1)
def boundary(t):
 u,c=np.unique(faceRows(t),axis=0,return_counts=True);return u[c==1],c
def vol(A):
 m=np.stack([A[:,i]-A[:,0]for i in [1,2,3]],axis=2);return abs(np.linalg.det(m))/6,m
def qr(x):return tuple(Q(float(v))for v in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def exactDet(x):
 a,b,c,d=map(qr,x);return dot(sub(b,a),cross(sub(c,a),sub(d,a)))
def planeBary(pa,pb):
 a,b,c=pa;n=np.cross(b-a,c-a);nl=np.linalg.norm(n);diff=pb-a;den=nl**2
 u=np.einsum('ij,j->i',np.cross(diff,c-a),n)/den;v=np.einsum('ij,j->i',np.cross(b-a,diff),n)/den
 return float(np.abs(diff@n/nl).max()),float(np.minimum.reduce([u,v,1-u-v]).min())
srcFace=src[F];ex=set(map(tuple,np.sort(srcFace,axis=1)));orig=srcFace
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
def cmp(t,Z):
 B,C=boundary(t);bf=set(map(tuple,B));missing=np.flatnonzero([tuple(x)not in bf for x in np.sort(orig,axis=1)]);new=np.array(sorted(bf-ex),int)
 assigned={int(i):[]for i in missing};newrows=[]
 for j,ids in enumerate(new):
  matches=[]
  for i in missing:
   er,ba=planeBary(Z[orig[i]],Z[ids])
   if er<1e-10 and ba>=-1e-10:matches.append(int(i));assigned[int(i)].append(j)
  newrows.append({'nodeIds':ids.tolist(),'matches':matches})
 parents=[]
 for i in missing:
  base=Z[orig[i]];n=np.cross(base[1]-base[0],base[2]-base[0]);k=int(np.argmax(abs(n)));cols=[j for j in range(3)if j!=k];a=Polygon(base[:,cols]);children=[Polygon(Z[new[j]][:,cols])for j in assigned[int(i)]];union=unary_union(children)
  parents.append({'oldFace':int(i),'children':assigned[int(i)],'symDiff':float(a.symmetric_difference(union).area),'overlap':float(max(0,sum(x.area for x in children)-union.area))})
 return {'faces':len(B),'missing':len(missing),'new':len(new),'matchesAllSingle':all(len(x['matches'])==1 for x in newrows),'parentMaxDifferenceMm2':max((x['symDiff']for x in parents),default=0.),'parentMaxOverlapMm2':max((x['overlap']for x in parents),default=0.),'allFixedUsed':bool(np.isin(pins,np.unique(t)).all()),'allSourceUsed':bool(np.isin(src,np.unique(t)).all()),'nonmanifold':int((C>2).sum()),'newRows':newrows,'missingIds':missing.tolist()}
before=cmp(T,W);badnew=sorted(set(n for a in before['newRows']for n in a['nodeIds']if n not in set(src.tolist())))
Z=W.copy();edgeBindings=[]
for j in badnew:
 parents=sorted(set(i for a in before['newRows']if j in a['nodeIds']for i in a['matches']))
 common=set(orig[parents[0]])
 for i in parents[1:]:common&=set(orig[i])
 assert len(common)==2,(j,parents,common)
 a,b=sorted(common);pa,pb=qr(W[a]),qr(W[b]);d=sub(pb,pa);k=max(range(3),key=lambda x:abs(d[x]));t=(Q(float(W[j,k]))-pa[k])/d[k]
 assert 0<t<1
 P0=tuple(pa[k]+t*d[k]for k in range(3));Z[j]=np.array([float(z)for z in P0])
 edgeBindings.append({'node':int(j),'edge':[int(a),int(b)],'parents':parents,'tExact':str(t),'originalFloatToEdgeMm':float(np.linalg.norm(W[j]-Z[j])),'virtualExactPosition':[str(z)for z in P0],'fixedEdge':bool(a in pins and b in pins)})
assert np.array_equal(Z[src],W[src])and np.array_equal(Z[pins],W[pins])
print('EDGE_BINDINGS',json.dumps(edgeBindings),flush=True)
v,_=vol(Z[T]);ii=np.flatnonzero(v<=1e-12);details=[]
for i in ii:
 c=Z[T[i]];points=np.r_[c.mean(0)[None,:],.15*c.sum(0)[None,:]+.4*c];w=[winding(x)for x in points];d=exactDet(c)
 # Remove only if every sample is independently classified void; still require
 # same boundary geometry and verify all retained fixed vertices.
 details.append({'index':int(i),'nodeIds':T[i].tolist(),'volumeMm3':float(v[i]),'exactDetNumerator':str(d.numerator),'exactDetDenominator':str(d.denominator),'exactZero':d==0,'winding':w,'allVoid':all(abs(x)<1e-5 for x in w)})
remove=np.array([x['index']for x in details if x['allVoid']],int);use=np.ones(len(T),bool);use[remove]=False
after=cmp(T[use],Z);vnew,m=vol(Z[T[use]]);vf=tri-tri.mean((0,1));sv=float(np.einsum('ij,ij->i',vf[:,0],np.cross(vf[:,1],vf[:,2])).sum()/6)
result={'before':{k:v for k,v in before.items()if k not in ('newRows',)},'slivers':details,'removed':len(remove),'after':after,'volumeRatio':float(vnew.sum()/abs(sv)),'minVolume':float(vnew.min()),'tooSmall':int((vnew<=1e-12).sum()),'conditionAbove1e4':int((np.linalg.cond(m)>1e4).sum()),'originalNodesExact':True,'edgeBindings':edgeBindings,'releaseReady':False}
print('SLIVER_RESULT',json.dumps(result),flush=True);(O/'receipt.json').write_text(json.dumps(result,indent=2))
