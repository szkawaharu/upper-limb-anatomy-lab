"""Derive conservative static per-source-vertex screw-weight intervals that
preserve a baseline separating plane for every newly contacted triangle
pair from the two rejected local candidates. Numerical SAT axes selected
from baseline exact F32 geometry; analytic trigonometric orbit extrema and
root bracketing, rounding reserve. Does NOT certify pairs not yet tested,
continuous angles, all tissue, or a release."""
from pathlib import Path
import json,numpy as np,itertools,sys
from scipy.optimize import brentq
src=Path('work0500/scap-common-chart0500.py').read_text();exec(compile(src[:src.index('fits=[];rows=[]')],'source','exec'))
old=O;O=Path('work0530/results');tag='chartbest';base=json.load(open(old/'chartbest0500.json'))['selected'];terms=np.array(base['terms']);A,G=evalmat(z,terms);raw=A@np.array(base['params']);t0,fac=smoothclip(raw)
b=rigs[135];rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=rot.as_rotvec();d=p-r0;th=N(om);T=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);T2=T@T;V=np.eye(3)+(1-np.cos(th))/th**2*T+(th-np.sin(th))/th**3*T2;vel=np.linalg.solve(V,d);axis=om/th;pitch=np.dot(vel,axis)/th;center=r0+np.cross(om,vel)/th**2
k='v58RhomboidMajor';l='v58Serratus';km=keys.index(k);s=regions[km];x=X[s];y=np.fromfile(old/f'{k}-chartbest-135.f32','<f4').reshape(-1,3).astype(float)/S;f=fs[km];u=np.fromfile(R.parent/f'{l}-135.f32','<f4').reshape(-1,3).astype(float)/S;g=np.fromfile(R/f'{l}-faces.bin','<u4').reshape(-1,3)
tt=t0[s];Q=x-center;ax=Q@axis;rv=Q-ax[:,None]*axis;sv=np.cross(axis,rv);dv=center+ax[:,None]*axis;replay=dv+np.cos(th*tt[:,None])*rv+np.sin(th*tt[:,None])*sv+tt[:,None]*pitch*th*axis;assert N(replay-y).max()<.001
pairs={}
for mode in ('whole','self'):
 baseRows=json.load(open(old/f'exact-chartbest-135-{mode}/receipt.json'))['rows'];d0={tuple(q['pair']):q for q in baseRows}
 for tag in ('local-scalar-12_6-3-guard','local-scalar-12_6-3-guard-bone','contact-interior-scalar-12-3-guard','contact-interior-scalar-12-3-guard-bone'):
  rows=json.load(open(O/f'exact-{tag}-135-{mode}/receipt.json'))['rows']
  for row in rows:
   q=d0[tuple(row['pair'])];p0={(i,j)for i,j,*_ in q['actualHits']};p1={(i,j)for i,j,*_ in row['actualHits']};new=p1-p0
   if new:assert tuple(row['pair']) in ((k,l),(k,k));pairs.setdefault(tuple(row['pair']),set()).update(new)
def sep(a,b):
 ea=np.roll(a,-1,axis=0)-a;eb=np.roll(b,-1,axis=0)-b;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);cand=[na,nb]+[np.cross(p,q)for p in ea for q in eb]+[np.cross(na,p)for p in ea]+[np.cross(nb,q)for q in eb]
 c=np.array(cand);n=N(c);c=c[n>1e-10]/n[n>1e-10,None];c=np.r_[c,-c];a0=a@c.T;b0=b@c.T;gap=b0.min(0)-a0.max(0);i=int(np.argmax(gap));return c[i],float(gap[i]),float(a0[:,i].max()),float(b0[:,i].min())
def interval(i,n,plane):
 # allowed projection <= plane. Critical points of analytic trig orbit.
 aa=float(rv[i]@n);bb=float(sv[i]@n);cc=float(pitch*th*(axis@n));dd=float(dv[i]@n-plane);v0=float(tt[i]);func=lambda t:aa*np.cos(th*t)+bb*np.sin(th*t)+cc*t+dd
 if func(v0)>-1e-7:return v0,v0,'roundingHold'
 A0=bb*th;B0=-aa*th;R0=np.hypot(A0,B0);cuts=[0.,1.]
 if R0>0 and abs(cc)<=R0:
  phi=np.arctan2(-B0,A0);alpha=np.arccos(np.clip(-cc/R0,-1,1))
  for sign in (-1,1):
   for j in range(-2,3):
    t=(sign*alpha-phi+2*np.pi*j)/th
    if 0<t<1:cuts.append(float(t))
 cuts=sorted(set(cuts));roots=[]
 for a,b in zip(cuts,cuts[1:]):
  fa=func(a);fb=func(b)
  if fa*fb<0:roots.append(brentq(func,a,b,xtol=1e-13))
  elif abs(fa)<1e-10:roots.append(a)
  elif abs(fb)<1e-10:roots.append(b)
 # where intervals between roots are inside; keep connected component at base.
 ts=sorted(set([0.,1.,*roots]));j=max(0,min(len(ts)-2,int(np.searchsorted(ts,v0,side='right')-1)))
 if func((ts[j]+ts[j+1])/2)>0:return v0,v0,'roundingHold'
 lo=ts[j];hi=ts[j+1]
 # root-sided reserve in weight bounded by initial point
 if lo>0:lo=min(v0,lo+1e-8)
 if hi<1:hi=max(v0,hi-1e-8)
 return lo,hi,'interval'
lower=np.zeros(len(x));upper=np.ones(len(x));seen=set();witness=[];holds=set();badgap=0
for pair,ps in pairs.items():
 for i,j in sorted(ps):
  F=f[i];G=g[j]if pair[1]==l else f[j];A0=y[F];B0=u[G]if pair[1]==l else y[G];n,gap,ap,bp=sep(A0,B0)
  if gap<=.00012:
   # unresolved numerical separating reserve: hold every affected vertex
   # at identical original weight, no inferred clinical contact.
   badgap+=1
   for v in np.r_[F,G] if pair[1]==k else F:
    lower[v]=upper[v]=tt[v];seen.add(int(v));holds.add(int(v))
   witness.append({'pair':pair,'triangles':[i,j],'gapMm':gap,'method':'hold'});continue
  # keep the same plane with margin for F32 rounding; for fixed serratus
  # place near B, for self use midpoint.
  if pair[1]==l:
   plane=bp-min(.0002,gap*.4);rules=[(F,n,plane)]
  else:
   plane=(ap+bp)*.5;reserve=min(.0002,gap*.15);rules=[(F,n,plane-reserve),(G,-n,-plane-reserve)]
  for vs,nn,pp in rules:
   for v in vs:
    lo,hi,method=interval(int(v),nn,pp);seen.add(int(v));lower[v]=max(lower[v],lo);upper[v]=min(upper[v],hi)
    if method!='interval':holds.add(int(v))
  witness.append({'pair':pair,'triangles':[i,j],'gapMm':gap,'method':'plane','normal':n.tolist(),'planeMm':float(plane)})
vid=np.array(sorted(seen),int);assert np.all(lower[vid]<=tt[vid]+1e-9)and np.all(upper[vid]>=tt[vid]-1e-9)
ob=json.load(open(old/'chart-orbit-feasibility0500.json'));nr=0;op=0
for row in ob['rows']:
 i=row['id'];nr+=i in seen;op+=not any(max(lo,lower[i])<=min(hi,upper[i])for lo,hi in row['sampledClearWeightSegments'])
report={'scope':'Static baseline separating-plane intervals for newly contacted triangle pairs; numerical SAT and analytic screw projection roots. Not full contact proof.','pairs':len(witness),'vertices':len(vid),'holdCount':len(holds),'tinyGapPairs':badgap,'R7OverlapVertices':nr,'R7NoSampledClearSegmentAfterPlanes':op,'rows':[{'id':int(i),'lo':float(lower[i]),'hi':float(upper[i]),'baseWeight':float(tt[i])}for i in vid],'witnesses':witness,'releaseReady':False};(O/'contact-plane-interval-v3-0530.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items()if k not in ('rows','witnesses')})
