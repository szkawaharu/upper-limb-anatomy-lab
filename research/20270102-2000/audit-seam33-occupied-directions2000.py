"""Exact invariant diagnostics using all symbolic affine boundary equations.
Even where tetra vertices aren't individually fixed, combinations of barycentric
equalities may fix derivative directions; test local material bounds on those
subspaces without assuming any numerical free-node solution.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,itertools,math,sys,time
from scipy.spatial.transform import Rotation
O=Path('../grid2000');cert=O/(sys.argv[1]if len(sys.argv)>1 else 'shared-boundary-exact2000.json.gz');q=json.loads(gzip.decompress(cert.read_bytes()));n=tuple(q['n']);h=Q(q['h']);N=math.prod(n);st=(n[1]*n[2],n[2],1);form={int(i):({int(j):Q(v)for j,v in a},tuple(Q(v)for v in b))for i,a,b in q['forms']};special=set(form)
for i in range(N):
 if i not in form:form[i]=({i:Q(1)},(Q(0),Q(0),Q(0)))
gauge=O/(cert.stem.replace('.json','')+'-all-direction-gauge.json');rv=json.load(open(gauge))['bestRotation']if gauge.exists()else q['referenceRotation'];R=[[Q(float(v))for v in row]for row in Rotation.from_rotvec(rv).as_matrix().T]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(M):
 if len(M)==1:return M[0][0]
 if len(M)==2:return M[0][0]*M[1][1]-M[0][1]*M[1][0]
 return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])
def psd(M):
 d=len(M)
 return all(det([[M[i][j]for j in ids]for i in ids])>=0 for k in range(1,d+1)for ids in itertools.combinations(range(d),k))
def nullspace(a):
 # a: rows of 3 coefficients, incremental exact RREF
 basis={}
 for row in a:
  r=list(row)
  for k,x in sorted(basis.items()):
   v=r[k]
   if v:r=[a-v*b for a,b in zip(r,x)]
  k=next((i for i,v in enumerate(r)if v),None)
  if k is None:continue
  r=[v/r[k]for v in r]
  for i,x in list(basis.items()):
   if x[k]:basis[i]=[a-x[k]*b for a,b in zip(x,r)]
  basis[k]=r
  if len(basis)==3:return []
 b=[]
 for j in range(3):
  if j in basis:continue
  v=[Q(0)]*3;v[j]=Q(1)
  for k,r in basis.items():v[k]=-r[j]
  b.append(tuple(v))
 return b
mask=np.load(O/'seam33-occupied-mask.npz')['mat'];counts=[0]*4;bad=[0]*6;emptyBad=[0]*5;first=[];ts=time.time();dims=[];bases=[];differentials=[]
for c in np.indices(tuple(v-1 for v in n)).reshape(3,-1).T:
 start=sum(int(v)*s for v,s in zip(c,st))
 for perm in itertools.permutations(range(3)):
  ids=[start]
  for ax in perm:ids.append(ids[-1]+st[ax])
  if not any(i in special for i in ids):counts[0]+=1;continue
  coeff=[None]*3;C=[None]*3
  for k,ax in enumerate(perm):
   fi,bi=form[ids[k]];fj,bj=form[ids[k+1]]
   coeff[ax]={j:fj.get(j,Q(0))-fi.get(j,Q(0))for j in set(fi)|set(fj)}
   C[ax]=tuple((a-b)/h for a,b in zip(bj,bi))
  support=set().union(*(f.keys()for f in coeff));V=nullspace([[f.get(j,Q(0))for f in coeff]for j in sorted(support)]);d=len(V);counts[d]+=1
  if not d:continue
  # differential values Jv are independent of every free symbolic vector
  Y=[tuple(sum(v[k]*C[k][j]for k in range(3))for j in range(3))for v in V]
  # Orthonormalize exact fixed differential domain basis for gauge optimization.
  Vf=np.array([[float(x)for x in v]for v in V]).T;Yf=np.array([[float(x)for x in v]for v in Y]).T;Qf,Rf=np.linalg.qr(Vf,mode='reduced');Zf=Yf@np.linalg.inv(Rf);Bf=np.zeros((3,3));Df0=np.zeros((3,3));Bf[:,:d]=Qf;Df0[:,:d]=Zf;dims.append(d);bases.append(Bf);differentials.append(Df0)
  G0=[[dot(a,b)for b in V]for a in V];G1=[[dot(a,b)for b in Y]for a in Y];M=[[dot(a,[dot(r,b)for r in R])for b in Y]for a in V]
  sl=psd([[4*G1[i][j]-G0[i][j]for j in range(d)]for i in range(d)]);su=psd([[4*G0[i][j]-G1[i][j]for j in range(d)]for i in range(d)])
  mono=psd([[100*(M[i][j]+M[j][i])-G0[i][j]for j in range(d)]for i in range(d)])
  # area only for dimension2; dimension3 fully determined differential requires
  # all area singular products and signed volume, handled independently.
  al=au=True
  if d==2:
   a=det(G0);b=det(G1);al=4*b>=a;au=b<=4*a
  vol=True
  if d==3:
   assert V==[(Q(1),Q(0),Q(0)),(Q(0),Q(1),Q(0)),(Q(0),Q(0),Q(1))]
   dy=det(Y);vol=Q(1,2)<=dy<=2
   def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
   co=[cross(Y[1],Y[2]),cross(Y[2],Y[0]),cross(Y[0],Y[1])];g=[[dot(a,b)for b in co]for a in co]
   al=psd([[4*g[i][j]-(1 if i==j else 0)for j in range(3)]for i in range(3)]);au=psd([[(4 if i==j else 0)-g[i][j]for j in range(3)]for i in range(3)])
  flags=[not sl,not su,not al,not au,not vol,not mono]
  if not mask[tuple(c)]:emptyBad=[x+int(y)for x,y in zip(emptyBad,flags[:5])];flags=[False]*5+[not mono]
  bad=[x+int(y)for x,y in zip(bad,flags)]
  if any(flags)and len(first)<30:first.append(dict(ids=ids,dim=d,flags=flags,sourceDirections=[[str(v)for v in a]for a in V],fixedDifferentials=[[str(v)for v in a]for a in Y]))
r=dict(scope=__doc__,certificate=cert.name,referenceRotation=rv,tets=sum(counts),dimensionCounts=counts,violationCountsOccupiedSingularLowerUpperAreaLowerUpperVolumeGlobalMono=bad,emptyMaterialDiagnostics=emptyBad,firstBad=first,materialDirectionalNecessaryPass=not any(bad[:5]),monotoneDirectionalNecessaryPass=not bad[5],seconds=time.time()-ts,releaseReady=False)
print({k:v for k,v in r.items()if k!='firstBad'},flush=True);(O/(cert.stem.replace('.json','')+'-affine-direction.json')).write_text(json.dumps(r,indent=2)+'\n')

np.savez_compressed(O/'seam33-fixed-directions2000.npz',dim=np.array(dims),basis=np.array(bases),differentials=np.array(differentials))
