"""Independent small disjoint local common-map block for trap-lower
witnesses outside first lattice. Same original grid phase; one geometric
center coefficient, exact fixed boundary. No anatomical owner or source
edit. Source partition of this new support remains required."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,itertools
from fractions import Fraction as Q
from scipy.optimize import minimize,LinearConstraint
from functools import lru_cache
D=Path('../../work1300/results');B=Path('../../work1300/low025');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];used=p['used'];r=json.load(open(B/'common-source-partition1200.json'));X=p['source'][:r['sourceVertices']];q=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()));src=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz')['source64'][used]
g=np.load(D/f'low-{mode}-0.25-0.081300.npz');phase=g['origin'];h=float(g['step']);n=g['sourceShape'];mainlo=phase;mainhi=phase+h*(n-1)
id0=74818;center=phase+np.rint((src[id0]-phase)/h)*h;lo=center-h;hi=center+h;assert np.any(hi<mainlo)or np.any(lo>mainhi),'not disjoint'
def weight(x):
 t=(x-lo)/h;i=np.floor(t).astype(int)
 if not ((t>=0)&(t<=2)).all():return 0.
 i=np.minimum(i,1);u=t-i;o=np.argsort(-u);v=u[o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];a=i.copy();b=a.copy();b[o[0]]+=1;c=b.copy();c[o[1]]+=1;d=a+1
 return sum(w[k]for k,e in enumerate([a,b,c,d])if np.array_equal(e,[1,1,1]))
@lru_cache(None)
def srcq(i):
 j=int(used[i]);return tuple(Q.from_float(float(c))/S for c in X[j])if j<len(X)else tuple(Q(v)for v in q[j-len(X)])
s=(Path('research')/'pec_three_exact_contact1230.py').read_text();s=s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U');exec(compile(s,'exact helper','exec'))
def axes(A,B):
 ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);out=[]
 for v in [na,nb]+[cross(a,b)for a in ea for b in eb]+[cross(na,a)for a in ea]+[cross(nb,b)for b in eb]:
  if not any(v):continue
  aa=[dot(p,v)for p in A];bb=[dot(p,v)for p in B];gap=min(bb)-max(aa)
  if gap<=0:gap=min(aa)-max(bb);v=tuple(-x for x in v)
  if gap>0:
   z=float(norm2(v))**.5;out.append((float(gap)/z,np.array([float(x)/z for x in v])))
 return out
root=Path('/tmp/stock-native1100');sr=json.load(open(root/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==.25);k='v59TrapLower';rr=next(x for x in sr['source']if x['id']==k)
def load(root,r,dtype):
 b=(root/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
stock=load(root,pose['files'][k],'<f4').astype(float)/float(S);rest=load(root/'reference',rr['files']['rest'],'<f4');G=load(root/'reference',rr['files']['faces'],'<u4')
w=json.loads(gzip.decompress((D/f'low025-{mode}-{k}-witness.json.gz').read_bytes()));A=[];b=[];rows=[]
for r in w['newOrIncreasedChildren']:
 if r['sourceParent']!='separated':continue
 fi,j=r['child'],r['neighborFace'];idx=F[fi];Bq=[tuple(Q.from_float(float(v))/S for v in rest[i])for i in G[j]];Aq=[srcq(int(i))for i in idx];cand=axes(Aq,Bq);assert cand
 def score(t):
  gap,a=t;return float((src[idx]@a).max()-(stock[G[j]]@a).min()+5e-5)
 gap,a=min(cand,key=lambda t:(score(t),-t[0]));lim=float((stock[G[j]]@a).min())-5e-5
 for i in idx:
  w0=weight(src[i]);A.append(w0*a);b.append(lim-float(src[i]@a))
 rows.append({'child':fi,'parent':r['originalParent'],'neighborFace':j,'sourceGapMm':gap,'initialViolationMm':score((gap,a)),'centerWeights':[weight(src[i])for i in idx]})
A=np.asarray(A);b=np.asarray(b);sol=minimize(lambda x:(.5*np.dot(x,x),x),np.zeros(3),jac=True,constraints=LinearConstraint(A,-np.inf,b),method='SLSQP',options={'ftol':1e-15,'maxiter':500});delta=sol.x;err=float((A@delta-b).max(initial=0));W=np.stack(np.meshgrid(*[lo[k]+h*np.arange(3)for k in range(3)],indexing='ij'),-1);W[1,1,1]+=delta
# Any tetra gradient is bounded by center tent's max path-edge slope.
# The independent exact stored-node certificate is run separately.
out={'scope':__doc__,'mode':mode,'centerMm':center.tolist(),'originMm':lo.tolist(),'highMm':hi.tolist(),'step':h,'sourceVertex':id0,'sourceVertexWeight':weight(src[id0]),'allWitnesses':rows,'solverSuccess':bool(sol.success),'message':str(sol.message),'maxLinearViolationMm':err,'centerDisplacementMm':delta.tolist(),'centerDisplacementMagnitudeMm':float(np.linalg.norm(delta)),'gridSHA':H(W.tobytes()),'disjointFromMain':True,'releaseReady':False}
np.savez_compressed(D/f'low-local-trap-{mode}1300.npz',origin=lo,step=h,mapped=W,sourceShape=np.array([3,3,3]));(D/f'low-local-trap-{mode}1300.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
