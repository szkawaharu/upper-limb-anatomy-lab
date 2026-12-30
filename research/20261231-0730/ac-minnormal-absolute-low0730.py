"""Research-only alternate AC articulation: preserve every original rigid
rotation and source muscle attachment; separate paired surfaces along the
source local articular normal using smooth elevation-dependent displacement.
Old single-point AC connection is NOT satisfied; keep separate from fixed
model. Source geometry feasibility, not clinical translation measurement."""
import importlib.util
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
import numpy as np,json
from scipy.spatial.transform import Rotation as R
O=z.O;N=lambda x:np.linalg.norm(x,axis=-1);ds={k:z.part(k)for k in ['scapula','clavicle']};grid=json.loads((O/'rig-grid0730.json').read_text())['rows'];patch=json.loads((O/'ac-patch0730.json').read_text());n=np.array(patch['clavicle']['planeAxes'][2]);n/=N(n)
sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);x=x[N(x)<35];di=ds[l][-1];src=z.dist(di,x);m=src<12;sets.append((k,l,x[m],src[m],di))
def calc(r,t):
 out=[]
 for k,l,x,src,di in sets:
  xx=r.apply(x)+t if k=='scapula' else r.inv().apply(x-t)
  X=ds[l][0];lb=N(np.maximum(np.maximum(X.min(0)-xx,xx-X.max(0)),0));m=lb<.2;d=lb.copy();d[m]=z.dist(di,xx[m]);out.append((d,src))
 return out
import sys
plane=int(sys.argv[1]); rows=[]
for a in grid:
 if a['plane']!=plane or a['angle']>30:continue
 e=a['angle'];r=z.rel(a['bones'])
 def slack(v):
  d=calc(r,n*v)
  return min(float((q[0]-(np.full(len(q[0]),.04) if e>0 else np.minimum(q[1],0))).min())for q in d)
 hi=max(.6,2.65*np.sin(.5*np.pi*min(e/135,1)));lo=0.;s0=slack(0)
 if e==0 or s0>=-1e-7:hi=0.
 else:
  assert slack(hi)>=-1e-7,(plane,e,hi,slack(hi))
  for _ in range(10):
   mid=(lo+hi)/2
   if slack(mid)>=-1e-7:hi=mid
   else:lo=mid
 rows.append({'angle':e,'plane':plane,'normalMinimumUpperBoundMm':float(hi),'lowerBracketMm':float(lo),'stockSlack':float(s0),'verifiedSlack':float(slack(hi))})
 print(plane,e,hi,rows[-1]['verifiedSlack'],flush=True)
 (O/f'ac-minnormal-absolute-low-p{plane}.json').write_text(json.dumps(rows,separators=(',',':')))
