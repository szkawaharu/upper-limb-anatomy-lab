"""Exact integer Bernstein matrix certificates for a line segment
between two lower trapezius ambient lattice fields. Volume, all-direction
singular and cofactor area [.5,2] plus fixed-reference strong monotonicity.
The ideal coefficient interpolation is NOT the nonlinear measured
bone trajectory or contact/real-device verification."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys,time,math
from fractions import Fraction
D=Path('../grid1400');G=Path('../grid0330');H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
tags={0:'identity',30:'lower-scapula-gap-a30-0300',60:'lower-scapula-gap-a60-0300',90:'lower-smooth-ambient-a90-h16-rank00200',135:'lower-visible-seam-a171-interguard2-0330',171:'lower-visible-seam-a171-interguard2-0330'}
a0=int(sys.argv[1]);a1=int(sys.argv[2]);maxDepth=int(sys.argv[3])if len(sys.argv)>3 else 5;z1=np.load(D/(tags[a1]+'.npz'));n=tuple(map(int,z1['n']));h=int(z1['step']);assert h==16
if a0==0:V0=z1['lo']+h*np.indices(n).reshape(3,-1).T;R0=np.eye(3)
else:
 z0=np.load(D/(tags[a0]+'.npz'));assert np.array_equal(z0['lo'],z1['lo'])and np.array_equal(z0['n'],z1['n'])and z0['step']==z1['step'];V0=z0['field'];R0=z0['referenceRotation']
V1=z1['field'];assert len(V0)==len(V1);R1=z1['referenceRotation'];pin=z1['pinTrunk'];assert np.array_equal(V0[pin],V1[pin])
def ints(x,den=None):
 r=[float(v).as_integer_ratio()for v in np.asarray(x).ravel()];d=max(b for _,b in r)if den is None else den;assert all(d%b==0 for _,b in r);return [u*(d//b)for u,b in r],d
_,d0=ints(V0);_,d1=ints(V1);den=max(d0,d1);A,_=ints(V0,den);B,_=ints(V1,den);A=[tuple(A[3*i:3*i+3])for i in range(len(V0))];B=[tuple(B[3*i:3*i+3])for i in range(len(V1))];K=den*h
def det(C):
 a,b,c=C;return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def twice(a):return tuple(2*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def psd(M):
 if any(M[i][i]<0 for i in range(3)):return False
 if any(M[i][i]*M[j][j]<M[i][j]*M[j][i]for i in range(3)for j in range(i)):return False
 return det(M)>=0
def bands(G,K2,scale):
 return psd([[4*G[i][j]-(scale*K2 if i==j else 0)for j in range(3)]for i in range(3)]) and psd([[(4*scale*K2 if i==j else 0)-G[i][j]for j in range(3)]for i in range(3)])
def co(C):return [cross(C[1],C[2]),cross(C[2],C[0]),cross(C[0],C[1])]
def point(C,K):
 # exact endpoint/midpoint violation independent of sufficient Bernstein
 k2=K*K;k3=k2*K;vol=det(C);G=[[dot(C[i],C[j])for j in range(3)]for i in range(3)];E=co(C);T=[[dot(E[i],E[j])for j in range(3)]for i in range(3)]
 return k3<=2*vol<=4*k3 and bands(G,k2,1) and bands(T,k2*k2,1)
def interval(C,D,K):
 k2=K*K;k3=k2*K
 d0=det(C);d3=det(D);d1=sum(det([D[j]if j==k else C[j]for j in range(3)])for k in range(3));d2=sum(det([C[j]if j==k else D[j]for j in range(3)])for k in range(3));bern=[3*d0,d1,d2,3*d3]
 if 2*min(bern)<3*k3 or max(bern)>6*k3:return False
 G1=[[dot(C[i],D[j])+dot(D[i],C[j])for j in range(3)]for i in range(3)]
 # endpoints separately verified and midpoint may be checked on subdivision.
 if not bands(G1,k2,2):return False
 E0=[twice(v)for v in co(C)];E2=[twice(v)for v in co(D)];E1=[add(cross(C[i],D[j]),cross(D[i],C[j]))for i,j in [(1,2),(2,0),(0,1)]];E=[E0,E1,E2]
 for k in [1,2,3]:
  g=[[sum(math.comb(2,i)*math.comb(2,k-i)*dot(E[i][a],E[k-i][b])for i in range(3)if 0<=k-i<=2)for b in range(3)]for a in range(3)]
  if not bands(g,k2*k2,4*math.comb(4,k)):return False
 return True
# Each tetra segment carries its own scaled integer endpoints while
# all actual physical coefficients remain exact by doubling denominator.
def cert(C,D,K,depth):
 if not point(C,K)or not point(D,K):return 'sampleFailure',depth
 if interval(C,D,K):return 'proved',depth
 M=[add(c,d)for c,d in zip(C,D)]
 if not point(M,2*K):return 'sampleFailure',depth
 if depth>=maxDepth:return 'unresolved',depth
 a,da=cert([twice(c)for c in C],M,2*K,depth+1);b,db=cert(M,[twice(d)for d in D],2*K,depth+1)
 return ('sampleFailure'if 'sampleFailure'in [a,b]else 'unresolved'if 'unresolved'in [a,b]else 'proved',max(da,db))
refs=[]
for label,R in [('identity',np.eye(3)),('start',R0),('end',R1)]:
 I,d=ints(R.T);refs.append((label,[tuple(I[3*i:3*i+3])for i in range(3)],d))
def monotone(C,K,R,d):
 M=[[dot(R[i],C[j])for j in range(3)]for i in range(3)];Q=[[100*(M[i][j]+M[j][i])-(K*d if i==j else 0)for j in range(3)]for i in range(3)];return psd(Q)
stride=np.array([n[1]*n[2],n[2],1]);idx=np.arange(len(A)).reshape(*n)[:-1,:-1,:-1].ravel();rows=[];wits=[]
for order in itertools.permutations(range(3)):
 counts={'proved':0,'unresolved':0,'sampleFailure':0};depthMax=0;mons={label:0 for label,_,_ in refs}
 for i0 in idx:
  i=int(i0);C=[None]*3;E=[None]*3
  for ax in order:
   j=i+int(stride[ax]);C[ax]=sub(A[j],A[i]);E[ax]=sub(B[j],B[i]);i=j
  ans,depth=cert(C,E,K,0);counts[ans]+=1;depthMax=max(depthMax,depth)
  if ans!='proved'and len(wits)<100:wits.append(dict(cell=int(i0),perm=order,status=ans))
  for label,R,d in refs:
   if not(monotone(C,K,R,d)and monotone(E,K,R,d)):mons[label]+=1
 row=dict(permutation=order,tets=len(idx),counts=counts,maxDepth=depthMax,commonReferenceFailures=mons);rows.append(row);print(row,flush=True)
mt={k:sum(r['counts'][k]for r in rows)for k in ['proved','unresolved','sampleFailure']};mo={k:sum(r['commonReferenceFailures'][k]for r in rows)for k,_,_ in refs};q=dict(scope=__doc__,angle=[a0,a1],fieldStartSHA=H(V0.tobytes()),fieldEndSHA=H(V1.tobytes()),unchangedOwnerNodes=len(pin),rows=rows,material=mt,referenceFailures=mo,allMaterialBounded=not(mt['unresolved']or mt['sampleFailure']),hasCommonStrongMonotoneReference=any(x==0 for x in mo.values()),witnesses=wits,seconds=time.time()-ts,releaseReady=False)
(G/f'lower-linear-interguard2-material-{a0}-{a1}-0300.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k not in ['rows','witnesses']})
