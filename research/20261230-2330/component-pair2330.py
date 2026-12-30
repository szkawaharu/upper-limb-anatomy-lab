"""Stored linear ambient interpolation, exact local component material proof.
For each source tetra, certify base determinant and Gram Bernstein.
If endpoint correction support intersects mapped tetra AABB, use local
component Frobenius bound c and row rank r. Let J=(1-t)J0+tJ1 and
E=(1-t)C0 J0+t C1 J1. Then ||E J^-1||_F <= max(c_i)*(1+||J0-J1||_F/sigma_min(J)).
Its nuclear norm <= max(sqrt(r_i)*c_i)*(same factor), by nuclear norm
convexity. This avoids union-rank pessimism, without relaxing the
original 0.5..2 determinant/singular bounds. Exact rational arithmetic
and upward integer square-root ceilings; outside supports use original
bounds plus 0.0001 reserve. Stored artificial path, not actual app rig.
"""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys,math,time
from fractions import Fraction as Q
D=Path('work2330interp');m=sys.argv[1];kind=sys.argv[2];a=float(sys.argv[3]);b=float(sys.argv[4]);H=lambda x:hashlib.sha256(x).hexdigest()
def load(a,k):
 d=Path('work2330anchors');return np.load(d/(f'anchor-fine-{m}-{a:.12g}.npz'if k=='fine'else f'anchor-field-{m}-{a:.12g}-{k}.npz'))
def support(a):
 if a==1.21875:d=Path('work2230recover/results/work2200bonefix'if m=='slide'else'work2230recover/results/work2200next')
 elif a==1.234375:d=Path('work2300transport'if m=='slide'else'work2300fit')
 else:raise ValueError(a)
 r=json.load(open(d/f'patch-prism-{m}-2_5.json'));assert r['tentInjectionSufficient']and not r['nonincidentIntersections']and not r['projectionFailures']
 x=np.load(d/f'vertex-delta-{m}.npz');shift={int(i):v for i,v in zip(x['indices'],x['deltaMm'])if np.any(v!=0)};out=[]
 for c in r['overlapComponents']:
  cs=[q for q in r['centers']if q['centers']in c['centers']];assert len(cs)==len(c['centers'])
  boxes=[(list(map(Q,q['supportLoExact'])),list(map(Q,q['supportHiExact'])))for q in cs]
  # A point of simultaneous support belongs to a clique of axis-aligned boxes.
  # Closed pairwise-intersecting axis-aligned boxes share a common point.
  # Enumerate every maximal clique; even if an active subset is smaller,
  # summing all nonnegative gradient bounds and negative trace lower bounds
  # from a containing clique is conservative. Union-of-boxes test against
  # a base tetra is intentionally overinclusive. This changes no threshold.
  adj=[{j for j in range(len(boxes))if i!=j and all(boxes[i][0][k]<=boxes[j][1][k] and boxes[j][0][k]<=boxes[i][1][k]for k in range(3))}for i in range(len(boxes))]
  cliques=[]
  def maximal(R,P,X):
   if not P and not X:cliques.append(tuple(sorted(R)));return
   for v in sorted(P.copy()):
    maximal(R|{v},P&adj[v],X&adj[v]);P.remove(v);X.add(v)
  maximal(set(),set(range(len(boxes))),set());assert set().union(*(set(z)for z in cliques))==set(range(len(boxes)))
  # Independent exhaustive cross-check for small connected components.
  if len(boxes)<=12:
   allsets=[]
   for k in range(1,len(boxes)+1):
    for z in itertools.combinations(range(len(boxes)),k):
     if all(max(boxes[i][0][q]for i in z)<=min(boxes[i][1][q]for i in z)for q in range(3)):allsets.append(set(z))
   assert {frozenset(z)for z in cliques}=={frozenset(z)for z in allsets if not any(z<v for v in allsets)}
  for clique in cliques:
   z=[cs[i]for i in clique];bx=[boxes[i]for i in clique];ids=[i for star in z for i in star['centers']]
   L=sum(Q(str(q['gradFrobeniusUpper']))for q in z);rank=int(np.count_nonzero(np.any(np.array([shift[i]for i in ids])!=0,0)));assert 1<=rank<=3
   nuc=L*{1:Q(1),2:Q(10,7),3:Q(7,4)}[rank];out.append((bx,L,nuc))
 return out

supportA,supportB=support(a),support(b)
A=load(a,kind);B=load(b,kind);n=tuple(map(int,A['sourceShape']));h=Q.from_float(float(A['step']));lo=tuple(Q.from_float(float(v))for v in A['origin']);assert h.denominator==1 and np.array_equal(A['origin'],B['origin']) and np.array_equal(A['sourceShape'],B['sourceShape']) and A['step']==B['step']
def at(q,angle):
 if kind!='fine':
  return [tuple(Q.from_float(float(v))for v in row)for row in q['mapped'].reshape(-1,3)]
 base=load(angle,'main');W=base['mapped'];L=tuple(Q.from_float(float(v))for v in base['origin']);hh=Q.from_float(float(base['step']));N=tuple(map(int,base['sourceShape']));assert hh%h==0 and all((lo[j]-L[j])%h==0 for j in range(3));disp=q['displacement'].reshape(-1,3)
 def pos(x):
  k=tuple(min(N[i]-2,int((x[i]-L[i])//hh))for i in range(3));u=[(x[i]-L[i])/hh-k[i]for i in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[i]for i in o];ww=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert min(ww)>=0 and sum(ww)==1
  a=list(k);b=a.copy();b[o[0]]+=1;c=b.copy();c[o[1]]+=1;d=[j+1 for j in a];return tuple(sum(w*Q.from_float(float(W[tuple(p)][i]))for w,p in zip(ww,[a,b,c,d]))for i in range(3))
 out=[]
 for c,d in zip(itertools.product(*(range(s)for s in n)),disp):
  x=tuple(lo[i]+c[i]*h for i in range(3));p=pos(x);out.append(tuple(p[i]+Q.from_float(float(d[i]))for i in range(3)))
 return out
X=at(A,a);Y=at(B,b);den=math.lcm(*(x.denominator for r in X+Y for x in r));X=[tuple(x.numerator*(den//x.denominator)for x in r)for r in X];Y=[tuple(x.numerator*(den//x.denominator)for x in r)for r in Y];K=den*int(h);K2=K*K;K3=K2*K
idx=np.arange(len(X)).reshape(*n)[:-1,:-1,:-1].ravel();stride=[n[1]*n[2],n[2],1]
def det(M):
 a,b,c=M;return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def pd(M):return M[0][0]>0 and M[0][0]*M[1][1]-M[0][1]*M[1][0]>0 and det(M)>0
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def ibox(support):
 return [([(tuple(math.floor(x*den)for x in l),tuple(math.ceil(x*den)for x in h))for l,h in bx],L,N)for bx,L,N in support]
boxA=ibox(supportA);boxB=ibox(supportB)
def local(P,ids,groups):
 lo=[min(P[i][k]for i in ids)for k in range(3)];hi=[max(P[i][k]for i in ids)for k in range(3)]
 C=N=Q(0)
 for boxes,c,n in groups:
  if any(all(lo[k]<=u[k] and l[k]<=hi[k]for k in range(3))for l,u in boxes):C=max(C,c);N=max(N,n)
 return C,N
def sqrtceil(x):
 # integer exact upper bound at 1e-9 resolution
 assert x>=0
 n=(x.numerator*10**18+x.denominator-1)//x.denominator;y=math.isqrt(n);y+=y*y<n
 r=Q(y,10**9);assert r*r>=x;return r
rows=[];t=time.time();lower=Q(5001,10000);upper=Q(19999,10000);failing=[]
for o in itertools.permutations(range(3)):
 bad=[0,0,0,0];supported=0;dlo=slo=Q(2);dhi=shi=Jmax=Q(0)
 for i0 in idx:
  i=int(i0);C=[None]*3;E=[None]*3;ids=[i]
  for ax in o:
   j=i+stride[ax];C[ax]=tuple(X[j][k]-X[i][k]for k in range(3));E[ax]=tuple(Y[j][k]-Y[i][k]for k in range(3));i=j;ids.append(i)
  d0=3*det(C);d3=3*det(E);d1=sum(det([E[j]if j==k else C[j]for j in range(3)])for k in range(3));d2=sum(det([C[j]if j==k else E[j]for j in range(3)])for k in range(3));v=[d0,d1,d2,d3]
  ds=max(sum((M[i][j]-(K if i==j else 0))**2 for i in range(3)for j in range(3))for M in [C,E])
  ca,na=local(X,ids,boxA);cb,nb=local(Y,ids,boxB)
  if ca or cb:
   supported+=1;d=sqrtceil(Q(ds,K2));dr=sqrtceil(Q(sum((C[i][j]-E[i][j])**2 for i in range(3)for j in range(3)),K2));assert d<1
   factor=1+dr/(1-d);corr=max(ca,cb)*factor;nuc=max(na,nb)*factor
   dl=Q(min(v),3*K3)*(1-nuc);du=Q(max(v),3*K3)*(1+nuc/3)**3
   sl=(1-d)*(1-corr);su=(1+d)*(1+corr);J=d+max(ca,cb)*(1+d)
   verdict=[dl>=Q(1,2)and du<=2,sl>=Q(1,2),su<=2,J<1 and corr<1]
  else:
   # Original 0.5..2 limits with explicitly stated 0.0001 reserve.
   dl=Q(min(v),3*K3);du=Q(max(v),3*K3)
   gg=[[[2*dot(C[i],C[j])for j in range(3)]for i in range(3)],[[dot(C[i],E[j])+dot(E[i],C[j])for j in range(3)]for i in range(3)],[[2*dot(E[i],E[j])for j in range(3)]for i in range(3)]]
   sl=lower;su=upper;J=sqrtceil(Q(ds,K2))
   verdict=[dl>=lower and du<=upper,all(pd([[10**8*M[i][j]-(2*5001**2*K2 if i==j else 0)for j in range(3)]for i in range(3)])for M in gg),all(pd([[(2*19999**2*K2 if i==j else 0)-10**8*M[i][j]for j in range(3)]for i in range(3)])for M in gg),ds<K2]
  for k,x0 in enumerate(verdict):bad[k]+=not x0
  if not all(verdict)and len(failing)<100:failing.append({'permutation':o,'cellSourceIndex':int(i0),'supported':bool(ca or cb),'verdict':verdict,'detLower':str(dl),'detUpper':str(du),'singularLower':str(sl),'singularUpper':str(su),'globalL':str(J)})
  dlo=min(dlo,dl);dhi=max(dhi,du);slo=min(slo,sl);shi=max(shi,su);Jmax=max(Jmax,J)
 rows.append({'permutation':o,'tetrahedra':len(idx),'supportTetrahedra':supported,'failures':bad,'detLower':str(dlo),'detUpper':str(dhi),'singularLower':str(slo),'singularUpper':str(shi),'globalDisplacementLipschitzUpper':str(Jmax)})
o={'scope':__doc__,'mode':m,'block':kind,'interval':[a,b],'rows':rows,'failedTotal':[sum(z['failures'][k]for z in rows)for k in range(4)],'firstFailures':failing,'seconds':time.time()-t,'releaseReady':False};(D/f'component-interp-{m}-{kind}-{a:.12g}-{b:.12g}.json').write_text(json.dumps(o,indent=2));print(m,kind,a,b,o['failedTotal'],flush=True)
