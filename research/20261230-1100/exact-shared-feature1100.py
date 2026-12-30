from fractions import Fraction as Q
"""Exact integer shared-feature intersection audit on actual Float32 mesh
coordinates. All dyadic coordinates are scaled to a common integer grid; no
tolerance/rounding. Non-adjacent intersection remains a separate SAT/VTK test.
For noncoplanar shared vertex pairs use exact plane-cut interval directions;
coplanar shared edge/vertex use exact projected orientation/cone tests.
"""
import numpy as np,time,json,sys,itertools,hashlib
from pathlib import Path
root=Path(__file__).parent
def sub(a,b):return (a[0]-b[0],a[1]-b[1],a[2]-b[2])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def plus(a,b):return (a[0]+b[0],a[1]+b[1],a[2]+b[2])
def mul(a,s):return (a[0]*s,a[1]*s,a[2]*s)
def proj(a,k):return tuple(a[i]for i in range(3)if i!=k)
def orient(a,b):return a[0]*b[1]-a[1]*b[0]
def cone(u,v,p):
 d=orient(u,v)
 if not d:return False
 return orient(u,p)*d>=0 and orient(p,v)*d>=0
def cut_vec(u,v,d,e):
 if d==0 and e!=0:return u
 if e==0 and d!=0:return v
 if d*e<0:return plus(mul(u,abs(e)),mul(v,abs(d)))
 return None
def relation(P,A,B,na,nb):
 shared=tuple(v for v in A if v in B)
 if not shared:raise ValueError('nonshared')
 if len(shared)==3:return 'duplicate'
 if not any(na)or not any(nb):return 'degenerate'
 o=P[shared[0]]
 if len(shared)==2:
  t=next(v for v in A if v not in shared);s=next(v for v in B if v not in shared)
  if dot(na,sub(P[s],o))!=0:return 'ok-edge-noncoplanar'
  k=max(range(3),key=lambda i:abs(na[i]));edge=proj(sub(P[shared[1]],o),k);a=orient(edge,proj(sub(P[t],o),k));b=orient(edge,proj(sub(P[s],o),k))
  if a*b>0:return 'extra-edge-coplanar'
  if a*b<0:return 'ok-edge-coplanar'
  return 'degenerate'
 Au=[sub(P[v],o)for v in A if v!=shared[0]];Bu=[sub(P[v],o)for v in B if v!=shared[0]]
 da,ea=dot(nb,Au[0]),dot(nb,Au[1]);db,eb=dot(na,Bu[0]),dot(na,Bu[1])
 if da*ea>0 or db*eb>0:return 'ok-vertex-separated-plane'
 if da==ea==db==eb==0:
  k=max(range(3),key=lambda i:abs(na[i]));u,v=map(lambda t:proj(t,k),Au);p,q=map(lambda t:proj(t,k),Bu)
  if cone(u,v,p)or cone(u,v,q)or cone(p,q,u)or cone(p,q,v):return 'extra-vertex-coplanar'
  return 'ok-vertex-coplanar'
 ca=cut_vec(Au[0],Au[1],da,ea);cb=cut_vec(Bu[0],Bu[1],db,eb)
 if ca is None or cb is None:return 'invalid-cut'
 k=max(range(3),key=lambda i:abs(ca[i]))
 if ca[k]==0 or cb[k]==0:return 'invalid-cut'
 # exact plane intersection line. A nonzero dot product sign determines the half-line.
 if any(cross(ca,cb)):return 'invalid-cut'
 return 'extra-vertex-noncoplanar' if ca[k]*cb[k]>0 else 'ok-vertex-opposite'
def tests():
 A=(0,1,2);B=(0,1,3);P=[(0,0,0),(4,0,0),(1,3,0),(1,-3,0),(1,1,2),(2,2,0),(2,1,1),(0,-1,1),(1,1,0),(0,-1,0)]
 def normal(f):a,b,c=[P[v]for v in f];return cross(sub(b,a),sub(c,a))
 def c(A,B):return relation(P,A,B,normal(A),normal(B))
 assert c(A,B)=='ok-edge-coplanar';assert c(A,(0,1,5))=='extra-edge-coplanar';assert c(A,(0,1,4))=='ok-edge-noncoplanar'
 assert c(A,(0,3,9)).startswith('ok');assert c(A,(0,5,8)).startswith('degenerate')or c(A,(0,5,8)).startswith('extra')
 # noncoplanar plane cut along a ray interior of A, constructed from two opposite z values.
 P.extend([(1,1,2),(1,1,-2),(-1,-1,2),(-1,-1,-2)])
 assert c(A,(0,10,11))=='extra-vertex-noncoplanar';assert c(A,(0,12,13))=='ok-vertex-opposite'
tests()
def integer_grid(V):
 # Exact dyadic arithmetic with arbitrary Python integers, no 53-bit
 # floating conversion when one new coordinate is exceptionally tiny.
 v=np.asarray(V,dtype='<f4').astype(float)
 ratio=[[float(t).as_integer_ratio()for t in row]for row in v]
 denom=max(d for row in ratio for _,d in row);scale=denom.bit_length()-1
 out=[]
 for row in ratio:
  coords=tuple(n<<(scale-(d.bit_length()-1))for n,d in row)
  assert all(Q(x,denom)==Q(n,d)for x,(n,d)in zip(coords,row))
  out.append(coords)
 return out,scale
def pair_list(F,active=None):
 n=len(F);flat=F.ravel();ix=np.argsort(flat,kind='stable');s=flat[ix];sp=np.r_[0,np.flatnonzero(s[1:]!=s[:-1])+1,len(s)];keys=[]
 for a,b in zip(sp[:-1],sp[1:]):
  faces=(ix[a:b]//3).tolist()
  if len(faces)<2:continue
  for i,j in itertools.combinations(sorted(faces),2):
   if i!=j and (active is None or active[i] or active[j]):keys.append(i*n+j)
 k=np.unique(np.asarray(keys,dtype='int64'));return np.stack([k//n,k%n],1)
def audit(V,F,pairs=None):
 P,scale=integer_grid(V);faces=[tuple(map(int,f))for f in F];norm=[]
 for a,b,c in faces:norm.append(cross(sub(P[b],P[a]),sub(P[c],P[a])))
 if pairs is None:pairs=pair_list(F)
 counts={};w=[]
 for i,j in pairs:
  i=int(i);j=int(j);r=relation(P,faces[i],faces[j],norm[i],norm[j]);counts[r]=counts.get(r,0)+1
  if not r.startswith('ok'):w.append({'pair':[i,j],'kind':r})
 return dict(integerScale=scale,totalPairs=len(pairs),counts=counts,witnesses=w)
if __name__=='__main__':
 prev=root.parent/'recover1730';q=np.load(prev/'serratus-exact-source1730.npz');X=q['rest'];F=q['faces'];S=.00555
 ps=pair_list(F);print('SHARED_EXACT_PAIRS',len(ps),flush=True)
 candidates=[('source',X),('bone-final',np.load(prev/'restored-bone-flow-final-serratus1800.npz')['serratus'])]
 for p in sys.argv[1:]:
  candidates.append((Path(p).stem,np.load(p)['serratus']))
 rows=[]
 for tag,V in candidates:
  t=time.time();z=audit((V*S).astype('<f4'),F,ps);r={'tag':tag,'seconds':time.time()-t,**z};rows.append(r);print('SHARED_EXACT',json.dumps({k:v for k,v in r.items()if k!='witnesses'}),flush=True)
  (root/'serratus-shared-exact1830.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
