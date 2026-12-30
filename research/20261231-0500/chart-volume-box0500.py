"""Numerical tensor Bernstein determinant bounds in five original muscle
axis-aligned source envelopes (not anatomical interior classification).
Degree-3 scalar chart raw and screw directional derivative; adaptive
boxes with explicit long-double reserve. Does not claim exact interval
or global injectivity outside source envelope."""
from pathlib import Path
import json,numpy as np,math,sympy,itertools
from fractions import Fraction
# Reuse exact coefficient/analytic screw polynomial evaluator and clamp bound.
src=Path('work0500/chart-bernstein0500.py').read_text();exec(compile(src[:src.index('rows=[]\nfor angle')],'surface bound source','exec'))
# Tensor degree-d node inverse in each dimension; coefficient conversion
# on a box is tensor-product Bernstein, total degree polynomial embedded.
B=[]
for i in range(degree+1):
 row=[]
 for j0 in range(degree+1):
  z=Fraction(math.comb(degree,j0))*Fraction(i,degree)**j0*Fraction(degree-i,degree)**(degree-j0);row.append(sympy.Rational(z.numerator,z.denominator))
 B.append(row)
inv=sympy.Matrix(B).inv();I1=np.array([[np.longdouble(str(inv[i,j].p))/np.longdouble(str(inv[i,j].q))for j in range(degree+1)]for i in range(degree+1)],np.longdouble)
nodes=np.array(list(itertools.product(range(degree+1),repeat=3)),np.longdouble)/degree;shape=(degree+1,)*3
def bboxbound(lo,hi,a):
 q=lo[:,None]+(hi-lo)[:,None]*nodes[None];raw,dr=eval(q.reshape(-1,3),a);raw=raw.reshape((len(lo),)+shape);dr=dr.reshape((len(lo),)+shape)
 rc=np.einsum('ia,jb,kc,nabc->nijk',I1,I1,I1,raw,optimize=True);dc=np.einsum('ia,jb,kc,nabc->nijk',I1,I1,I1,dr,optimize=True);mn=rc.min((1,2,3))-reserve;mx=rc.max((1,2,3))+reserve;d0=dc.min((1,2,3))-reserve;d1=dc.max((1,2,3))+reserve;fm=facmax(mn,mx)+reserve;lower=1+np.minimum(d0,0)*fm-reserve;upper=1+np.maximum(d1,0)*fm+reserve;sample=1+actualfac(raw)*dr
 return lower,upper,sample.min((1,2,3)),sample.max((1,2,3))
def splitbox(lo,hi):
 mid=(lo+hi)/2;A=[];B=[]
 for z in itertools.product((0,1),repeat=3):
  z=np.array(z,bool);A.append(np.where(z,mid,lo));B.append(np.where(z,hi,mid))
 return np.concatenate(A),np.concatenate(B)
rows=[]
for a in (30,60,90,135):
 for k in keys:
  X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(np.longdouble)/np.longdouble(str(S));low=X.min(0);high=X.max(0)
  # start regular 4^3 source-envelope boxes.
  frac=np.array(list(itertools.product(range(4),repeat=3)),np.longdouble)/4;lo=low+(high-low)*frac;hi=low+(high-low)*(frac+.25);totalVol=float(np.prod(high-low));boundedVol=0.;sampleBadVol=0.;uncertain=0.;boundsLo=np.inf;boundsHi=-np.inf;sampleLo=np.inf;sampleHi=-np.inf;history=[]
  for dep in range(5):
   if not len(lo):break
   l=[];h=[];sm=[];sx=[]
   for j in range(0,len(lo),200):
    q,w,e,r=bboxbound(lo[j:j+200],hi[j:j+200],a);l.append(q);h.append(w);sm.append(e);sx.append(r)
   l=np.concatenate(l);h=np.concatenate(h);sm=np.concatenate(sm);sx=np.concatenate(sx);v=np.prod(hi-lo,1);good=(l>=.5)&(h<=2);bad=(sm<.5)|(sx>2);keep=~(good|bad);boundedVol+=float(v[good].sum());sampleBadVol+=float(v[bad].sum());sampleLo=min(sampleLo,float(sm.min()));sampleHi=max(sampleHi,float(sx.max()))
   if good.any():boundsLo=min(boundsLo,float(l[good].min()));boundsHi=max(boundsHi,float(h[good].max()))
   history.append({'depth':dep,'boxes':len(lo),'bounded':int(good.sum()),'sampleViolationBoxes':int(bad.sum()),'unresolved':int(keep.sum()),'sampleMin':float(sm.min()),'sampleMax':float(sx.max())})
   if dep==4:uncertain=float(v[keep].sum());break
   lo,hi=splitbox(lo[keep],hi[keep])
  row={'angle':a,'muscle':k,'aabbMm':[low.astype(float).tolist(),high.astype(float).tolist()],'volumeMm3':totalVol,'boundedEnvelopeFraction':boundedVol/totalVol,'sampleViolationEnvelopeBoxFraction':sampleBadVol/totalVol,'unresolvedEnvelopeFraction':uncertain/totalVol,'sampleDetRange':[sampleLo,sampleHi],'boundedDetRange':[boundsLo,boundsHi],'history':history};rows.append(row);print(a,k,round(row['boundedEnvelopeFraction'],4),round(row['sampleViolationEnvelopeBoxFraction'],4),row['sampleDetRange'],flush=True)
  (O/'chart-volume-box0500.json').write_text(json.dumps({'scope':__doc__,'selected':selected['source'],'degree':degree,'rows':rows,'releaseReady':False},indent=2))
