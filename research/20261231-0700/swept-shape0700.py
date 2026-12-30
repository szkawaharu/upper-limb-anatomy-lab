"""Exact integer Bernstein certificates for squared edge/area ratios along
linear interpolation between exact Float32 stock and joint candidate at one
fixed rig pose. Existing out-of-band ratios use strict stock-relative bound,
without numerical tolerance. Not actual angle-continuity or tissue volume."""
from pathlib import Path
from math import comb,lcm
import numpy as np,json,sys
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');k='v60DeltMid';tag=sys.argv[1] if len(sys.argv)>1 else 'joint-lock1'
F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3)
def exact(x):
 y=np.ldexp(x.astype(float),70);assert np.all(y==np.trunc(y));return [tuple(int(v)for v in r)for r in y]
x=exact(X)
sub=lambda a,b:tuple(u-v for u,v in zip(a,b))
add=lambda a,b:tuple(u+v for u,v in zip(a,b))
dot=lambda a,b:sum(u*v for u,v in zip(a,b))
cross=lambda a,b:(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def poly_vec(v):
 n=2*len(v)-1;c=[0]*n
 for i,a in enumerate(v):
  for j,b in enumerate(v):c[i+j]+=dot(a,b)
 return c
def bern(power):
 n=len(power)-1;z=lcm(*(comb(n,k) for k in range(n+1)))
 return [sum(power[k]*comb(i,k)*(z//comb(n,k))for k in range(i+1))for i in range(n+1)]
def split(b):
 n=len(b)-1;rows=[b]
 for t in range(n):rows.append([a+c for a,c in zip(rows[-1],rows[-1][1:])])
 return [rows[i][0] << (n-i) for i in range(n+1)],[rows[n-i][-1] << i for i in range(n+1)]
def cert(b,depth=0):
 if min(b)>=0:return 0
 if b[0]<0 or b[-1]<0:return -1
 if depth>=18:return 1
 a,c=split(b);r=cert(a,depth+1)
 if r==-1:return r
 s=cert(c,depth+1)
 return -1 if s==-1 else max(r,s)
def single(p,rest):
 # ratio in [.5,2]; squared ratio in [.25,4]. If already outside,
 # preserve exact original stock as lower/upper (no tolerance).
 lo=min(rest,4*p[0]);hi=max(16*rest,4*p[0]);q=[4*v for v in p]
 low=q.copy();low[0]-=lo;high=[-v for v in q];high[0]+=hi
 return cert(bern(low)),cert(bern(high))
rows=[]
for a in ((int(sys.argv[2]),) if len(sys.argv)>2 else (90,135,171)):
 root=R.parent if a>=135 else Path('/tmp/stock-trap0330');Q=np.fromfile(root/f'{k}-{a}.f32','<f4').reshape(-1,3);Y=np.fromfile(O/f'{k}-{tag}-{a}.f32','<f4').reshape(-1,3);q=exact(Q);y=exact(Y);d=[sub(b,a)for a,b in zip(q,y)];changed=np.any(Q!=Y,1);r={}
 for name,top in [('edge',E),('face',F)]:
  ids=np.flatnonzero(changed[top].any(1));stats={'affected':len(ids),'certifiedBoth':0,'violations':[],'unresolved':[]}
  for j in ids:
   ii=list(map(int,top[j]));i,k0=ii[:2];u=sub(q[k0],q[i]);du=sub(d[k0],d[i]);ur=sub(x[k0],x[i])
   if name=='edge':p=poly_vec([u,du]);rest=dot(ur,ur)
   else:
    l=ii[2];v=sub(q[l],q[i]);dv=sub(d[l],d[i]);vr=sub(x[l],x[i]);rr=cross(ur,vr);rest=dot(rr,rr);p=poly_vec([cross(u,v),add(cross(du,v),cross(u,dv)),cross(du,dv)])
   b0,b1=single(p,rest)
   if b0==-1 or b1==-1:stats['violations'].append([int(j),b0,b1])
   elif b0 or b1:stats['unresolved'].append([int(j),b0,b1])
   else:stats['certifiedBoth']+=1
  r[name]=stats
 row={'angle':a,**r};rows.append(row);print(a,[(n,z['affected'],z['certifiedBoth'],len(z['violations']),len(z['unresolved']))for n,z in r.items()],flush=True)
(O/f'{tag}-linear-exact-shape0700.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
