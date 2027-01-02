"""Exact rational H1.5 source boundary trace and static proxy equations.
Prove consistency or contradiction of boundary equations independently of
the floating SVD. The chart itself and geometry remain unverified.
"""
from pathlib import Path
import numpy as np,json,math,time,hashlib,itertools
from scipy.spatial.transform import Rotation
from fractions import Fraction as Q
from functools import lru_cache
G=Path('../grid1900');O=Path('../grid1930');P=Path('../grid1500/deltoid-raw');R=Path('../grid1830/serratus')
S=Q(111,20000);h=Q(3,2);lo=tuple(map(Q,[73.5,273,33]));hi=tuple(map(Q,[99,291,87]));n=tuple(int((b-a)/h)+1 for a,b in zip(lo,hi));stride=(n[1]*n[2],n[2],1)
def weights(p,lo,n,h):
 u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];v=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in v)
 o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]]
 st=(n[1]*n[2],n[2],1);j=[sum(cell[k]*st[k]for k in range(3))]
 for k in o:j.append(j[-1]+st[k])
 return {i:x for i,x in zip(j,w)if x}
def canon(v):
 x,y,z=map(lambda z:Q(float(z)),v);return (-(x+14),Q(17,10)/S+z-1341,y+72+Q(2,25)/S)
def in_box(p):return all(a<=v<=b for a,b,v in zip(lo,hi,p))
class Map:
 def __init__(self,p):
  z=np.load(p);self.lo=tuple(Q(float(v))for v in z['lo']);self.n=tuple(map(int,z['n']));self.h=Q(float(z['step']));self.field=z['field']
 @lru_cache(None)
 def value(self,i):return tuple(Q(float(v))for v in self.field[i])
 def eval(self,p):
  w=weights(p,self.lo,self.n,self.h);return tuple(sum((a*self.value(i)[k]for i,a in w.items()),Q(0))for k in range(3))
mD=Map(G/'deltoid-fresh1351900.npz');mS=Map(G/'serratus-fresh1351900-h12.npz')
def interp(a,b,t):return tuple(u+t*(v-u)for u,v in zip(a,b))
def material(name,rawPath,facePath):
 raw=np.fromfile(rawPath,'<f8').reshape(-1,3);F=np.fromfile(facePath,'<u4').reshape(-1,3)
 X=np.c_[-(raw[:,0]+14),1.7/float(S)+raw[:,2]-1341,raw[:,1]+72+.08/float(S)]
 @lru_cache(None)
 def vertex(i):return canon(raw[i])
 T=X[F];mn=T.min(1);mx=T.max(1);sel=((mx>=np.array(lo,float)-1e-8)&(mn<=np.array(hi,float)+1e-8)).all(1)
 pts=set();segments=0;coplanar=0
 for ax in range(3):
  aa=[k for k in range(3)if k!=ax]
  for val in (lo[ax],hi[ax]):
   ii=np.flatnonzero(sel&(mn[:,ax]<=float(val)+1e-8)&(mx[:,ax]>=float(val)-1e-8))
   for i in ii:
    t=[vertex(int(j))for j in F[i]];v=[x[ax]-val for x in t]
    if all(x==0 for x in v):coplanar+=1;continue
    pp=set()
    for j,k in ((0,1),(1,2),(2,0)):
     if v[j]==0:pp.add(t[j])
     if v[j]*v[k]<0:pp.add(interp(t[j],t[k],v[j]/(v[j]-v[k])))
    if not pp:continue
    if len(pp)==1:
     p=next(iter(pp))
     if in_box(p):pts.add(p)
     continue
    assert len(pp)==2
    a,b=sorted(pp);u=[v-w for w,v in zip(a,b)];t0=Q(0);t1=Q(1)
    for k in aa:
     if not u[k]:
      if not lo[k]<=a[k]<=hi[k]:t0=Q(2);break
      continue
     w=sorted([(lo[k]-a[k])/u[k],(hi[k]-a[k])/u[k]]);t0=max(t0,w[0]);t1=min(t1,w[1])
    if t0>t1:continue
    ts={t0,t1}
    for k in aa:
     if u[k]:
      for j in range(n[k]):
       q=(lo[k]+j*h-a[k])/u[k]
       if t0<q<t1:ts.add(q)
    ud=u[aa[0]]-u[aa[1]];ad=(a[aa[0]]-lo[aa[0]])-(a[aa[1]]-lo[aa[1]])
    if ud:
     for j in range(-(n[aa[1]]-1),n[aa[0]]):
      q=(j*h-ad)/ud
      if t0<q<t1:ts.add(q)
    for q in ts:
     p=interp(a,b,q);assert in_box(p);pts.add(p)
    segments+=1
 assert not coplanar
 print(name,'segments',segments,'exact points',len(pts),flush=True)
 return sorted(pts),raw
D,_=material('post',P/'v60DeltPost-rawAtlas.bin',P/'v60DeltPost-faces.bin');M,_=material('mid',P/'v60DeltMid-rawAtlas.bin',P/'v60DeltMid-faces.bin');SS,raw=material('serratus',R/'rawAtlas.bin',R/'faces.bin')
proxy=np.fromfile(R/'proxyStatic.bin','u1').astype(bool);assert proxy.sum()==56829
static=[]
for v in raw[proxy]:
 p=canon(v)
 if in_box(p):assert mS.eval(p)==p;static.append(p)
assert len(static)==1121
# Independent owner screen: no true deltoid pins within this patch.
rr=np.load(G/'deltoid-fresh1351900.npz');dlo=tuple(Q(float(v))for v in rr['lo']);dn=tuple(map(int,rr['n']));dh=Q(float(rr['step']));pins=np.union1d(rr['pinScapula'],rr['pinHumerus'])
for i in pins:
 v=np.unravel_index(int(i),dn);assert not in_box(tuple(dlo[k]+dh*int(v[k])for k in range(3)))
eq=[(p,mD.eval(p))for p in D+M]+[(p,mS.eval(p))for p in SS]+[(p,p)for p in static]
# Sparse rational incremental Gaussian elimination. Choose lowest column;
# exact arithmetic and independent original equation substitution.
rows={};support=set();ts=time.time();maxnnz=0
for k,(p,y) in enumerate(eq):
 a=weights(p,lo,n,h);support.update(a);b=list(y)
 while a:
  i=min(a);v=a[i]
  if i not in rows:
   a={j:x/v for j,x in a.items()};b=[x/v for x in b];rows[i]=(a,b);maxnnz=max(maxnnz,len(a));break
  old,rhs=rows[i]
  for j,x in old.items():
   u=a.get(j,Q(0))-v*x
   if u:a[j]=u
   else:a.pop(j,None)
  b=[x-v*z for x,z in zip(b,rhs)]
 else:assert all(x==0 for x in b),(k,b)
 if k%500==0:print('eq',k,'rank',len(rows),'nnz max',maxnnz,'seconds',round(time.time()-ts,1),flush=True)
# Independent backwards representation as affine expressions of all free
# variables, identify forced nodes exactly, then recheck each raw equation.
free=support-set(rows);forms={i:({i:Q(1)},[Q(0)]*3)for i in free}
for i,(a,b) in sorted(rows.items(),reverse=True):
 c={};bb=b.copy()
 for j,v in a.items():
  if j==i:continue
  f,r=forms[j]
  bb=[x-v*y for x,y in zip(bb,r)]
  for k,z in f.items():
   w=c.get(k,Q(0))-v*z
   if w:c[k]=w
   else:c.pop(k,None)
 forms[i]=(c,bb)
for p,y in eq:
 w=weights(p,lo,n,h);c={};b=[Q(0)]*3
 for i,v in w.items():
  f,r=forms[i];b=[u+v*z for u,z in zip(b,r)]
  for j,x in f.items():
   q=c.get(j,Q(0))+v*x
   if q:c[j]=q
   else:c.pop(j,None)
 assert not c and tuple(b)==y
forced={i:y for i,(a,y) in forms.items()if not a}
# All forced-pair 2-Lipschitz exact integer/rational check. Fast numerical
# screening with conservative margin, exact near-or-over-limit comparisons.
ids=sorted(forced);xx=np.indices(n).reshape(3,-1).T[np.array(ids)]*float(h)+np.array(lo,float);yy=np.array([[float(v)for v in forced[i]]for i in ids]);i,j=np.triu_indices(len(ids),1);dist=np.linalg.norm(xx[i]-xx[j],axis=1);m=np.linalg.norm(yy[i]-yy[j],axis=1)/dist
# Exact all forced pair 2-Lipschitz check on common integer scale.
den=math.lcm(2,*(v.denominator for a in forced.values() for v in a));Xint=[tuple(int((lo[k]+h*int(t))*den)for k,t in enumerate(np.unravel_index(i,n)))for i in ids];Yint=[tuple(int(v*den)for v in forced[i])for i in ids]
bad=0;closest=None;verified=0
for a in range(len(ids)):
 for b in range(a):
  x=sum((u-v)**2 for u,v in zip(Xint[a],Xint[b]));y=sum((u-v)**2 for u,v in zip(Yint[a],Yint[b]))
  assert x>0;bad+=y>4*x;verified+=1
  if closest is None or y*closest[1]>closest[0]*x:closest=(y,x,a,b)
assert verified==len(m)
k=int(m.argmax());result=dict(scope=__doc__,exactTraceCounts=dict(post=len(D),mid=len(M),serratus=len(SS),static=len(static)),exactEquationCount=len(eq),supportNodes=len(support),exactRank=len(rows),freeSupportNodes=len(free),exactForcedNodes=len(forced),allEquationsExactSymbolicRecheck=True,forcedPairNumericalMax=float(m[k]),forcedPairsNumericalCount=len(m),allForcedPairExactChecked=verified,allForcedPairExactBad=bad,commonIntegerDenominatorBits=den.bit_length(),exactMaxRatioSquared=str(Q(closest[0],closest[1])),maxWitness=dict(a=int(ids[i[k]]),b=int(ids[j[k]]),sourceA=xx[i[k]].tolist(),sourceB=xx[j[k]].tolist(),targetA=[str(v)for v in forced[ids[i[k]]]],targetB=[str(v)for v in forced[ids[j[k]]]]),seconds=time.time()-ts,releaseReady=False)
# Immutable tetra all material bounds and reference monotonicity in exact
# integer arithmetic. These certify only the 1,167 fully determined tets.
sc=Path('research/20261231-1000/exact-grid-material1000.py').read_text();exec(sc[sc.index('def sub('):sc.index('stride=np.array')])
pr=json.load(open(O/'shared-patch-proper-rotation1930.json'))['boxes'][0]['properRotationNumericalScreen'];rv=max(pr,key=lambda x:x['min'])['rotvec'];rot=Rotation.from_rotvec(rv).as_matrix().T
rQ=[[Q(float(v))for v in row]for row in rot];rden=math.lcm(*(v.denominator for row in rQ for v in row));rI=[[int(v*rden)for v in row]for row in rQ]
I={i:tuple(int(v*den)*h.denominator for v in row)for i,row in forced.items()};K=den*h.numerator;K2=K*K;K3=K2*K;fixedtet=0;fails=[0]*6
for base in np.indices(tuple(v-1 for v in n)).reshape(3,-1).T:
 start=sum(int(v)*s for v,s in zip(base,stride))
 for perm in itertools.permutations(range(3)):
  nodes=[start]
  for ax in perm:nodes.append(nodes[-1]+stride[ax])
  if not all(i in I for i in nodes):continue
  C=[None]*3
  for k,ax in enumerate(perm):C[ax]=sub(I[nodes[k+1]],I[nodes[k]])
  dd=det(C);sl,su=interval(C,K2);cof=[cross(C[1],C[2]),cross(C[2],C[0]),cross(C[0],C[1])];al,au=interval(cof,K2*K2)
  M=[[sum(rI[i][j]*C[k][j]for j in range(3))for k in range(3)]for i in range(3)]
  mm=[[100*(M[i][j]+M[j][i])-(K*rden if i==j else 0)for j in range(3)]for i in range(3)]
  flags=[not(K3<=2*dd<=4*K3),not sl,not su,not al,not au,not psd(mm)];fails=[x+int(y)for x,y in zip(fails,flags)];fixedtet+=1
result.update(exactFullyForcedTets=fixedtet,exactForcedTetFailVolumeSingularMinMaxPlaneAreaMinMaxMono=fails,exactReferenceRotation=rv)
# Self-contained exact affine boundary certificate: no raw model images or
# rejected geometry. All equations, forms and input SHA identify the research
# constraints and can be independently replayed offline after cloud restart.
import gzip
payload=dict(scope='Exact material boundary equations and symbolic solution forms; not a valid full field',lo=[str(x)for x in lo],hi=[str(x)for x in hi],h=str(h),n=n,referenceRotation=rv,eq=[[[str(v)for v in p],[str(v)for v in y]]for p,y in eq],forms=[[i,[[j,str(v)]for j,v in sorted(a.items())],[str(v)for v in y]]for i,(a,y)in sorted(forms.items())],inputFields={str(p):hashlib.sha256(p.read_bytes()).hexdigest()for p in [G/'deltoid-fresh1351900.npz',G/'serratus-fresh1351900-h12.npz']},releaseReady=False)
data=gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0)
out=Path('../grid2000');out.mkdir(exist_ok=True);(out/'phase1-boundary-exact2000.json.gz').write_bytes(data);result.update(affineCertificateSHA=hashlib.sha256(data).hexdigest(),affineCertificateBytes=len(data));(out/'phase1-boundary-export2000.json').write_text(json.dumps(result,indent=2)+'\n')
print('certificate',len(data),result['affineCertificateSHA'],flush=True)
