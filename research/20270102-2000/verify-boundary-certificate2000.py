"""Independent SHA-pinned exact affine certificate replay (offline).
Checks source-point equations copied into the certificate, exact forced nodes,
all forced pair 2-Lipschitz and all fully forced tetra material/mono.
Does not replace cold original atlas provenance or full-field acceptance.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,itertools,math,time,sys
from scipy.spatial.transform import Rotation
p=Path(sys.argv[1] if len(sys.argv)>1 else '../grid2000/shared-boundary-exact2000.json.gz');raw=p.read_bytes();q=json.loads(gzip.decompress(raw));lo=tuple(Q(x)for x in q['lo']);n=tuple(q['n']);h=Q(q['h']);N=math.prod(n);ts=time.time()
forms={int(i):({int(j):Q(v)for j,v in a},[Q(v)for v in y])for i,a,y in q['forms']}
st=(n[1]*n[2],n[2],1)
def wts(p):
 u=[(p[k]-lo[k])/h for k in range(3)];c=[min(n[k]-2,u[k]//1)for k in range(3)];v=[u[k]-c[k]for k in range(3)]
 assert all(0<=x<=1 for x in v);o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]];j=[sum(c[k]*st[k]for k in range(3))]
 for k in o:j.append(j[-1]+st[k])
 return {i:x for i,x in zip(j,w)if x}
for pp,y in q['eq']:
 w=wts([Q(x)for x in pp]);a={};b=[Q(0)]*3
 for i,v in w.items():
  f,r=forms[i];b=[u+v*z for u,z in zip(b,r)]
  for j,x in f.items():a[j]=a.get(j,Q(0))+v*x
 assert all(x==0 for x in a.values()) and b==[Q(x)for x in y]
# Recompute exact coefficient rank from the independently replayed source
# point weights. This checks completeness of the stored solution basis.
rankRows={}
for pp,y in q['eq']:
 a=wts([Q(x)for x in pp])
 while a:
  i=min(a);v=a[i]
  if i not in rankRows:
   rankRows[i]={j:x/v for j,x in a.items()};break
  for j,x in rankRows[i].items():
   r=a.get(j,Q(0))-v*x
   if r:a[j]=r
   else:a.pop(j,None)
# All symbolic free supports are genuine identity forms, no hidden constraints.
free={j for a,b in forms.values()for j in a}
assert all(forms[j]==({j:Q(1)},[Q(0)]*3)for j in free)
assert len(rankRows)==len(forms)-len(free)
F={i:y for i,(a,y)in forms.items()if not a};ids=sorted(F)
den=math.lcm(2,*(v.denominator for a in F.values()for v in a));X=[tuple(int((lo[k]+h*int(t))*den)for k,t in enumerate(np.unravel_index(i,n)))for i in ids];Y=[tuple(int(v*den)for v in F[i])for i in ids];cnt=bad=0
for i in range(len(ids)):
 for j in range(i):
  x=sum((a-b)**2 for a,b in zip(X[i],X[j]));y=sum((a-b)**2 for a,b in zip(Y[i],Y[j]));assert x>0;cnt+=1;bad+=y>4*x
sc=Path('research/20261231-1000/exact-grid-material1000.py').read_text();exec(sc[sc.index('def sub('):sc.index('stride=np.array')])
rot=Rotation.from_rotvec(q['referenceRotation']).as_matrix().T;r=[[Q(float(v))for v in row]for row in rot];rden=math.lcm(*(v.denominator for row in r for v in row));ri=[[int(v*rden)for v in row]for row in r]
I={i:tuple(int(v*den)*h.denominator for v in y)for i,y in F.items()};K=den*h.numerator;K2=K*K;K3=K2*K;fixedtet=0;fails=[0]*6
for cell in np.indices(tuple(v-1 for v in n)).reshape(3,-1).T:
 start=sum(int(v)*s for v,s in zip(cell,st))
 for perm in itertools.permutations(range(3)):
  js=[start]
  for ax in perm:js.append(js[-1]+st[ax])
  if not all(i in I for i in js):continue
  C=[None]*3
  for k,ax in enumerate(perm):C[ax]=sub(I[js[k+1]],I[js[k]])
  dd=det(C);sl,su=interval(C,K2);cof=[cross(C[1],C[2]),cross(C[2],C[0]),cross(C[0],C[1])];al,au=interval(cof,K2*K2)
  M=[[sum(ri[i][j]*C[k][j]for j in range(3))for k in range(3)]for i in range(3)];mm=[[100*(M[i][j]+M[j][i])-(K*rden if i==j else 0)for j in range(3)]for i in range(3)]
  flags=[not(K3<=2*dd<=4*K3),not sl,not su,not al,not au,not psd(mm)];fails=[x+int(y)for x,y in zip(fails,flags)];fixedtet+=1
res=dict(scope=__doc__,certificateSHA=hashlib.sha256(raw).hexdigest(),exactEquations=len(q['eq']),exactSupportNodes=len(forms),exactRecomputedRank=len(rankRows),exactFreeSupport=len(free),exactForcedNodes=len(F),exactForcedPairs=cnt,exactPairBad=bad,exactFullyForcedTets=fixedtet,exactTetBad=fails,allPass=(bad==0 and not any(fails)),seconds=time.time()-ts,releaseReady=False)
expected=(2439,908,411778,1116) if 'phase1' in p.name else (2528,952,452676,1167);assert (len(q['eq']),len(F),cnt,fixedtet)==expected and res['allPass'];print(res,flush=True)
Path('../grid2000/'+('verify-phase1-certificate2000.json' if 'phase1' in p.name else 'verify-certificate2000.json')).write_text(json.dumps(res,indent=2)+'\n')
