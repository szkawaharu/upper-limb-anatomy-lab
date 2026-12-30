"""Exact dyadic proof of whether the three zero-volume source components
are planar equal-support opposite-oriented sheets. Source triangles retained;
only a future separate volumetric material view may omit proven zero-thickness
support; no release or ownership alteration."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,itertools
O=Path('work0830/results');P=O/'component-mesh'/'audit';r=json.load(open(O/'source-component-nesting0830.json'))['rows'];out=[]
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cr2(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def area(p):return sum(a[0]*b[1]-a[1]*b[0]for a,b in zip(p,p[1:]+p[:1]))/2 if len(p)>=3 else Q(0)
def clip(poly,a,b):
 out=[]
 if not poly:return out
 for p,q in zip(poly,poly[1:]+poly[:1]):
  s=cr2(a,b,p);t=cr2(a,b,q);i=s>=0;j=t>=0
  if i:out.append(p)
  if i!=j:
   f=s/(s-t);out.append(tuple(x+(y-x)*f for x,y in zip(p,q)))
 return out
def intersect(a,b):
 a=list(a);b=list(b)
 if area(a)<0:a.reverse()
 if area(b)<0:b.reverse()
 for p,q in zip(b,b[1:]+b[:1]):a=clip(a,p,q)
 return abs(area(a))
def frac(x):return [str(x.numerator),str(x.denominator)]
for z in r:
 if z['signedVolumeMm3']!=0:continue
 k=z['muscle'];i=z['component'];v=np.fromfile(P/f'{k}-{i}.f32','<f4').reshape(-1,3);f=np.fromfile(P/f'{k}-{i}.u32','<u4').reshape(-1,3);v=[tuple(Q.from_float(float(x))for x in p)for p in v];a,b,c=(v[j]for j in f[0]);n=cross(sub(b,a),sub(c,a));assert any(n);cop=all(dot(n,sub(x,a))==0 for x in v);assert cop
 axis=max(range(3),key=lambda j:abs(n[j]));idx=[j for j in range(3)if j!=axis];tri=[tuple(tuple(v[j][q]for q in idx)for j in x)for x in f];areas=[area(list(q))for q in tri];assert all(areas)
 pos=[j for j,a in enumerate(areas)if a>0];neg=[j for j,a in enumerate(areas)if a<0]
 same=[(a,b,intersect(tri[a],tri[b]))for s in [pos,neg]for a,b in itertools.combinations(s,2)]
 overlaps={(a,b):intersect(tri[a],tri[b])for a in pos for b in neg}
 exact=all(c==0 for a,b,c in same) and all(sum(overlaps[a,b]for b in neg)==abs(areas[a])for a in pos) and all(sum(overlaps[a,b]for a in pos)==abs(areas[b])for b in neg)
 row={'muscle':k,'component':i,'sourceFaceIDs':z['sourceFaceIDs'],'allSourceVerticesCoplanarExactly':cop,'projectionDropAxis':axis,'positiveFaceIDs':pos,'negativeFaceIDs':neg,'positiveProjectedAreaExact':frac(sum(areas[j]for j in pos)),'negativeProjectedAreaExact':frac(-sum(areas[j]for j in neg)),'sameSignInteriorOverlapAreasExact':[[a,b,frac(c)]for a,b,c in same],'crossSignIntersectionAreasExact':[[a,b,frac(c)]for(a,b),c in overlaps.items()],'equalSupportOppositeOrientationExact':exact,'sourceRetained':True}
 out.append(row);print(k,i,'coplanar',cop,'pos/neg',len(pos),len(neg),'equal support',exact,flush=True)
(O/'source-planar-cancel0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
