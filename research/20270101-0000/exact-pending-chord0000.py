"""Exact rational Bernstein test for the numerically unresolved tetrahedra
of an ideal straight field chord. PSD principal minors, determinant,
singular and area bounds via all polynomial coefficients. Other tets
remain numerical; this is not actual nonlinear bone path or contact."""
import json,sys,itertools,numpy as np,sympy as sp
from pathlib import Path
from fractions import Fraction
from math import comb
D=Path('../grid1400');G=Path('../grid0000');base,tag=sys.argv[1:3];r=json.load(open(G/(tag+'-chord-bound0000.json')));ids=r['unresolvedIDs'];assert r['unresolvedTets']==len(ids)
a=np.load(D/(base+'.npz'));b=np.load(D/(tag+'.npz'));n=a['n'];h=sp.Rational(float(a['step']));t=sp.Symbol('t')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
def rat(x):return sp.Rational(float(x))
def Jmat(z,i):return sp.Matrix(3,3,lambda j,k:(rat(z['field'][ib[i,k],j])-rat(z['field'][ia[i,k],j]))/h)
def Rmat(z):return sp.Matrix(3,3,lambda j,k:rat(z['referenceRotation'][j,k]))
def bernstein(p):
 v=sp.Poly(sp.expand(p),t);n=max(int(v.degree()),0)if not v.is_zero else 0;c=[Fraction(v.nth(i))for i in range(n+1)];return [sum(c[i]*Fraction(comb(k,i),comb(n,i)) for i in range(k+1))for k in range(n+1)]
def split(b):
 v=list(b);l=[v[0]];r=[v[-1]]
 while len(v)>1:v=[(x+y)/2 for x,y in zip(v[:-1],v[1:])];l.append(v[0]);r.append(v[-1])
 return l,r[::-1]
def test(c):
 todo=[(c,0)];passed=0;maxdepth=0;bad=0;unknown=0
 while todo:
  b,d=todo.pop();maxdepth=max(maxdepth,d)
  if min(b)>=0:passed+=1;continue
  if b[0]<0 or b[-1]<0 or max(b)<0:bad+=1;continue
  if d>=25:unknown+=1;continue
  l,r=split(b);todo.extend([(l,d+1),(r,d+1)])
 return dict(certified=bad==0 and unknown==0,pieces=passed,bad=bad,unresolved=unknown,maxDepth=maxdepth)
rows=[]
for i in ids:
 A=Jmat(a,i);B=Jmat(b,i);J=A+(B-A)*t;R=Rmat(a)+(Rmat(b)-Rmat(a))*t;det=sp.expand(J.det());cof=sp.Matrix.hstack(J[:,1].cross(J[:,2]),J[:,2].cross(J[:,0]),J[:,0].cross(J[:,1]));g=J.T*J;h=cof.T*cof;M=(R.T*J+J.T*R)/2-sp.eye(3)/200
 polys={'volumeLower':det-sp.Rational(1,2),'volumeUpper':2-det}
 for name,Q in [('singularLower',g-sp.eye(3)/4),('singularUpper',4*sp.eye(3)-g),('areaLower',h-sp.eye(3)/4),('areaUpper',4*sp.eye(3)-h),('monotone',M)]:
  for k in [1,2,3]:
   for ix in itertools.combinations(range(3),k):polys[name+str(ix)]=Q.extract(ix,ix).det()
 rr=[]
 for name,p in polys.items():
  q=test(bernstein(p));rr.append(dict(constraint=name,**q));print(i,name,q,flush=True)
 rows.append(dict(tet=i,results=rr,allCertified=all(q['certified']for q in rr)))
out=dict(scope=__doc__,base=base,target=tag,rows=rows,allPendingCertified=all(x['allCertified']for x in rows),releaseReady=False);(G/(tag+'-chord-exact-pending0000.json')).write_text(json.dumps(out,indent=2));print('allPendingCertified',out['allPendingCertified'])
