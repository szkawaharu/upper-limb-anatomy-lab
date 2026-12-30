"""Exact source-topology-preserving local volumetric extension for general
small displacement vectors at nonowner surface vertex stars. Choose a
coordinate projection with consistent exact normal orientation. Compact
double-tetra hat support vanishes on cap and outer boundary. Verify fan
interior nonoverlap and other source faces outside support interiors.
Sum of corrections has global Lipschitz bound from exact support AABB
overlap components; bound <1 proves global injectivity. No nonlinear
actual rig or clinical acceptance."""
from pathlib import Path
import numpy as np,json,pickle,gzip,hashlib,sys,math
from fractions import Fraction as Q
from functools import lru_cache
D=Path(sys.argv[1]);G=Path(sys.argv[2]);a=float(sys.argv[3]);m=sys.argv[4];height=Q(sys.argv[5]);A=G/f'minslack-pose-{a:.12g}';B=G/'expanded-source';P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];used=p['used'];r=json.load(open(B/'common-source-partition1200.json'));n0=r['sourceVertices'];new=json.load(gzip.open(B/'common-source-partition1200-exact.json.gz'));M=json.load(open(P/'manifest.json'));rr=M['files']['sourceFloat32'];b=(P/rr['file']).read_bytes();assert H(b)==rr['sha256'];X=np.frombuffer(b,rr['dtype']).reshape(rr['shape']);base=pickle.load(open(G/'base-chart.pkl','rb'));fine=pickle.load(open(G/'fine-chart.pkl','rb'));grids=[]
for k in ['main','local','fine']:
 q=np.load(G/(f'minslack-fine-{m}-{a:.12g}.npz'if k=='fine'else f'minslack-field-{m}-{a:.12g}-{k}.npz'));W=q['displacement'if k=='fine'else'mapped'];flat=W.reshape(-1,3);ra=[float(v).as_integer_ratio()for v in flat.ravel()];den=max(y for x,y in ra);assert all(den%y==0 for x,y in ra);grids.append(([tuple(ra[3*j+i][0]*(den//ra[3*j+i][1])for i in range(3))for j in range(len(flat))],den))
def rat(row):
 t,ids,w,wd=row;I,gd=grids[t];return tuple(Q(sum(w[k]*I[ids[k]][j]for k in range(4)),wd*gd)for j in range(3))
@lru_cache(None)
def coord(j):
 q=base[j]
 if q is None:
  assert fine[j] is None;k=int(used[j]);return tuple(Q.from_float(float(v))/S for v in X[k])if k<n0 else tuple(Q(v)for v in new[k-n0])
 b=rat(q);f=fine[j];return b if f is None else tuple(x+y for x,y in zip(b,rat(f)))
def area2(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def clip(poly,fn):
 if not poly:return []
 out=[]
 for i,x in enumerate(poly):
  y=poly[(i+1)%len(poly)];u,v=fn(x),fn(y)
  if u>=0:out.append(x)
  if u*v<0:out.append(tuple((v*a-u*b)/(v-u)for a,b in zip(x,y)))
 return list(dict.fromkeys(out))
def plane(A):
 a,b,c=A;den=area2(a,b,c);assert den
 def lam(x):return (area2(x,b,c)/den,area2(a,x,c)/den,area2(a,b,x)/den)
 def z0(x):return sum(w*p[2]for w,p in zip(lam(x),A))
 return lam,z0,den
def xyarea(poly):return sum(poly[i][0]*poly[(i+1)%len(poly)][1]-poly[i][1]*poly[(i+1)%len(poly)][0]for i in range(len(poly))) if len(poly)>=3 else Q(0)
V=np.fromfile(A/f'{m}-decoded.bin','<f8').reshape(-1,3)/.00555;T=V[F];lo=T.min(1);hi=T.max(1);delta=np.load(D/f'vertex-delta-{m}.npz');centers=[(int(i),tuple(Q.from_float(float(x))for x in d))for i,d in zip(delta['indices'],delta['deltaMm'])if np.any(d!=0)]
# Tapered prism on each source triangle; common global vertex ordering
# determines shared side diagonals. Nonshifted cap vertices coincide with
# source vertices, and every exterior edge is fixed.
shifts=dict(centers);ids0={i:set(map(int,np.flatnonzero(np.any(F==i,axis=1))))for i in shifts}
adj={i:{j for j in shifts if i!=j and ids0[i]&ids0[j]}for i in shifts}
pool=set(shifts);components=[]
while pool:
 seed=min(pool);pool.remove(seed);stack=[seed];g=[]
 while stack:
  c=stack.pop();g.append(c)
  for v in sorted(adj[c]&pool):pool.remove(v);stack.append(v)
 components.append(g)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def grad2(P,D):
 e=[sub(x,P[0])for x in P[1:]];d=[sub(x,D[0])for x in D[1:]];det=dot(e[0],cross(e[1],e[2]))
 if not det:
  assert any(P[i]==P[j] and D[i]==D[j]for i in range(4)for j in range(i))
  return Q(0),Q(0)
 dual=[cross(e[1],e[2]),cross(e[2],e[0]),cross(e[0],e[1])]
 J=[[sum(d[i][k]*dual[i][l]for i in range(3))/det for l in range(3)]for k in range(3)]
 return sum(x*x for v in J for x in v),sum(J[i][i]for i in range(3))
zero=(Q(0),Q(0),Q(0));rows=[];fail=[];bounds=[]
for group in components:
 star=set().union(*(ids0[i]for i in group));ids=sorted(star)
 tri0=[[coord(int(k))for k in F[i]]for i in ids];choices=[]
 for ax in range(3):
  perm=tuple([i for i in range(3)if i!=ax]+[ax]);areas=[area2(*[tuple(v[k]for k in perm)for v in t])for t in tri0]
  if all(x>0 for x in areas)or all(x<0 for x in areas):choices.append((min(abs(float(x))for x in areas),perm))
 if not choices:fail.append({'centers':group,'reason':'no common coordinate graph'});continue
 perm=max(choices)[1];ax=perm[-1];tri=[]
 for i,t in zip(ids,tri0):
  f=F[i];a1=[tuple(v[k]for k in perm)for v in t];lam,z0,den=plane(a1);on=[int(v)in shifts for v in f];tri.append((i,f,a1,lam,z0,on))
 from collections import Counter
 ec=Counter(tuple(sorted((int(f[j]),int(f[(j+1)%3]))))for _,f,_,_,_,_ in tri for j in range(3))
 if any((n!=2 and (i in shifts or j in shifts))or n>2 for (i,j),n in ec.items()):fail.append({'centers':group,'reason':'nonmanifold or shifted boundary'})
 for i in range(len(tri)):
  for j in range(i+1,len(tri)):
   lam=tri[i][3];cp=list(tri[j][2])
   for k in range(3):cp=clip(cp,lambda x,k=k:lam(x)[k])
   if xyarea(cp):fail.append({'centers':group,'projectionOverlap':[tri[i][0],tri[j][0]]})
 maxGrad2=Q(0);traceLo=Q(0);traceHi=Q(0);ncheck=0;outside=[];vlist=[v for t in tri0 for v in t];lb=[min(v[k]for v in vlist)for k in range(3)];ub=[max(v[k]for v in vlist)for k in range(3)];lb[ax]-=height;ub[ax]+=height
 for face,f,a1,lam,z0,on in tri:
  order=np.argsort(f);aa=[a1[j]for j in order];dd=[shifts.get(int(f[j]),zero)for j in order];dd=[tuple(v[k]for k in perm)for v in dd];hh=[height if on[j]else Q(0)for j in order]
  for sign in (-1,1):
   cap=[(p[0],p[1],p[2]+sign*h)for p,h in zip(aa,hh)]
   PP=aa+cap;DD=dd+[zero]*3
   for t in [(0,1,2,5),(0,1,4,5),(0,3,4,5)]:
    gg,tt=grad2([PP[i]for i in t],[DD[i]for i in t]);maxGrad2=max(maxGrad2,gg);traceLo=min(traceLo,tt);traceHi=max(traceHi,tt)
  orig=np.array([[float(v[perm.index(k)])for k in range(3)]for v in a1]);lb0=orig.min(0);ub0=orig.max(0);lb0[ax]-=float(height);ub0[ax]+=float(height);cand=np.flatnonzero(((hi>=lb0-1e-8)&(lo<=ub0+1e-8)).all(1))
  for j in cand:
   if int(j) in star:continue
   poly=[tuple(coord(int(v))[k]for k in perm)for v in F[j]]
   for k in range(3):poly=clip(poly,lambda x,k=k:lam(x)[k])
   if not poly:continue
   def hhfn(x):return height*sum(v for v,isOn in zip(lam(x),on)if isOn)
   poly=clip(poly,lambda x:hhfn(x)-(x[2]-z0(x)));poly=clip(poly,lambda x:hhfn(x)+(x[2]-z0(x)));ncheck+=1
   if not poly:continue
   witness=tuple(sum(x[k]for x in poly)/len(poly)for k in range(3));value=hhfn(witness)-abs(witness[2]-z0(witness))
   if value>0:outside.append({'face':int(j),'incident':face,'heightMarginMm':float(value)})
 up=Q(math.ceil(math.sqrt(float(maxGrad2))*1000000)+1,1000000);assert up*up>=maxGrad2;bounds.append((tuple(lb),tuple(ub),up,group))
 rows.append({'centers':group,'projectionAxis':ax,'incidentFaces':len(tri),'testedClips':ncheck,'nonIncidentInteriorIntersections':outside,'gradFrobeniusUpper':float(up),'traceLowerExact':str(traceLo),'traceUpperExact':str(traceHi),'supportLoExact':[str(x)for x in lb],'supportHiExact':[str(x)for x in ub]})
# Connected components of overlapping AABBs cover every possible support
# co-occurrence; summing each component is a conservative local bound.
adj=[set()for _ in bounds]
for i,(lo,hi,_,_)in enumerate(bounds):
 for j in range(i+1,len(bounds)):
  l,u,_,_=bounds[j]
  if all(lo[k]<=u[k]and l[k]<=hi[k]for k in range(3)):adj[i].add(j);adj[j].add(i)
seen=set();groups=[]
for i in range(len(bounds)):
 if i in seen:continue
 st=[i];c=[];seen.add(i)
 while st:
  k=st.pop();c.append(k)
  for j in adj[k]:
   if j not in seen:seen.add(j);st.append(j)
 groups.append({'centers':[bounds[j][3]for j in c],'gradientUpper':sum(bounds[j][2]for j in c)})
# A simultaneous active set is a clique of closed AABB envelopes, not
# necessarily the entire connected component. Compute an exact covering of
# maximal cliques; the correction derivative norm is bounded by the largest
# sum of individual exact nonnegative bounds. This proves the same strict
# global Lipschitz <1 condition with a tighter sufficient upper bound.
import itertools
cliques=[]
def visit(R,P,X):
 if not P and not X:cliques.append(tuple(sorted(R)));return
 for v in sorted(P.copy()):
  visit(R|{v},P&adj[v],X&adj[v]);P.remove(v);X.add(v)
visit(set(),set(range(len(bounds))),set());assert set().union(*(set(x)for x in cliques))==set(range(len(bounds))) if bounds else cliques==[()]
for z in cliques:
 assert all(max(bounds[i][0][k]for i in z)<=min(bounds[i][1][k]for i in z)for k in range(3)) if z else True
 if z:assert not any(all(v in adj[i]for i in z)for v in range(len(bounds))if v not in z)
for g in groups:
 ids=[i for i,b in enumerate(bounds)if b[3]in g['centers']]
 if len(ids)<=12:
  cand=[]
  for k in range(1,len(ids)+1):
   for z in itertools.combinations(ids,k):
    if all(max(bounds[i][0][j]for i in z)<=min(bounds[i][1][j]for i in z)for j in range(3)):cand.append(set(z))
  assert {frozenset(z)for z in cliques if set(z)<=set(ids)}=={frozenset(z)for z in cand if not any(z<v for v in cand)}
connectedL=max((x['gradientUpper']for x in groups),default=Q(0));L=max((sum(bounds[i][2]for i in z)for z in cliques),default=Q(0));assert L<=connectedL;
q={'scope':__doc__,'mode':m,'angle':a,'heightMm':float(height),'centers':rows,'projectionFailures':fail,'nonincidentIntersections':sum(len(x['nonIncidentInteriorIntersections'])for x in rows),'overlapComponents':[{'centers':x['centers'],'gradientUpper':float(x['gradientUpper'])}for x in groups],'globalCorrectionGradientFrobeniusUpper':float(L),'connectedComponentGradientUpper':str(connectedL),'maximalSupportCliques':[{'centers':[bounds[i][3]for i in z],'gradientUpperExact':str(sum(bounds[i][2]for i in z))}for z in cliques],'globalCorrectionGradientExactUpper':str(L),'correctionSingularLower':float(1-L),'correctionSingularUpper':float(1+L),'correctionDeterminantLower':float((1-L)**3),'correctionDeterminantUpper':float((1+L)**3),'tentInjectionSufficient':L<1 and not fail,'releaseReady':False};(D/f'patch-prism-{m}-{str(height).replace("/","_")}.json').write_text(json.dumps(q,indent=2));print(m,a,'centers',len(centers),'h',height,'projection failures',len(fail),'nonincident interior',q['nonincidentIntersections'],'grad',float(L),flush=True)
if not (q['tentInjectionSufficient'] and not q['nonincidentIntersections']):sys.exit(2)
O=D/f'prism-pose-{a:.12g}';O.mkdir(exist_ok=True)
for f in B.iterdir():
 p=O/f.name
 if not p.exists():p.symlink_to(f.resolve())
Z=np.fromfile(A/f'{m}-f64eval.bin','<f8').reshape(-1,3).copy()
for i,shift in centers:
 x=coord(i);Z[i]=[float((v+d)*S)for v,d in zip(x,shift)]
hi=Z.astype('<f4');lo=(Z-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);mask=np.ones(len(Z),bool);mask[[i for i,d in centers]]=False
assert np.array_equal(dec[mask],np.fromfile(A/f'{m}-decoded.bin','<f8').reshape(-1,3)[mask]);assert np.all(lo.astype(float)-(dec-hi.astype(float))==0)
for k,v in [('hi',hi),('lo',lo),('decoded',dec),('f64eval',Z)]:v.tofile(O/f'{m}-{k}.bin')
b=json.load(open(A/f'{m}-split.json'));b.update({'scope':'Exact ideal base map composed with graph patch tapered-prism extension, research-only','baseDecodedSHA':b['decodedSHA'],'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(dec.tobytes()),'evalSHA':H(Z.tobytes()),'correctionCentres':len(centers),'deltaSHA':H((D/f'vertex-delta-{m}.npz').read_bytes()),'tentGradientUpper':q['globalCorrectionGradientFrobeniusUpper'],'releaseReady':False});(O/f'{m}-split.json').write_text(json.dumps(b,indent=2));print('COMPOSED',m,b['decodedSHA'],flush=True)
