"""Compare fixed-source-pivot relative twist/swing candidates. Exact signed distance from original triangulated AC surfaces, not clinical kinematics."""
import importlib.util
spec=importlib.util.spec_from_file_location("source","work0730/ac-source0730.py");z=importlib.util.module_from_spec(spec);spec.loader.exec_module(z)
from pathlib import Path
import numpy as np,json
from scipy.spatial.transform import Rotation as R
O=z.O; ds={k:z.part(k)for k in ['scapula','clavicle']};N=lambda x:np.linalg.norm(x,axis=-1)
patch=json.loads((O/'ac-patch0730.json').read_text());n=np.array(patch['clavicle']['planeAxes'][2]); n/=N(n)
sets=[]
for k,l in [('scapula','clavicle'),('clavicle','scapula')]:
 X,F,E,_,_=ds[k]; x=z.samples(X,F,E); x=x[N(x)<32]; di=ds[l][-1];src=z.dist(di,x)
 m=src<9; x=x[m];src=src[m]
 # Full sample near source joint; no new depth outside this selected region claimed here.
 sets.append((k,l,x,src,di));print(k,'samples',len(x),flush=True)
def calc(r,small=False):
 rows=[]
 for k,l,x,src,di in sets:
  if small: x=x[::5];src=src[::5]
  xx=(r if k=='scapula' else r.inv()).apply(x);d=z.dist(di,xx)
  extra=np.maximum(-d,0)-np.maximum(-src,0)
  rows.append({'pair':[k,l],'samples':len(x),'newOver01':int((extra>.1).sum()),'maxExtra':float(extra.max(initial=0)),'absoluteMaxDepth':float(np.maximum(-d,0).max(initial=0)),'rmsOver01':float(np.sqrt(np.mean(np.maximum(extra-.1,0)**2)))})
 return rows
def decomp(r):
 q=r.as_quat();a=n*np.dot(n,q[:3]);twist=R.from_quat(np.r_[a,q[3]]);swing=r*twist.inv();return swing,twist
out=[]
for a in [0,30,60,90,135,171]:
 base=z.rel(z.rows[a]);s,t=decomp(base);b=[]
 for f in [0,.1,.25,.5,.75,1]:
  r=R.from_rotvec(s.as_rotvec()*f)*t
  v=calc(r,small=False);b.append({'swingFactor':f,'relativeQ':r.as_quat().tolist(),'correctionDeg':float((r*base.inv()).magnitude()*180/np.pi),'metrics':v});print(a,f,[(x['newOver01'],round(x['maxExtra'],4))for x in v],flush=True)
 out.append({'angle':a,'twistAngleDeg':float(t.magnitude()*180/np.pi),'swingAngleDeg':float(s.magnitude()*180/np.pi),'variants':b})
 (O/'ac-swing0730.json').write_text(json.dumps({'axis':n.tolist(),'rows':out},indent=2))
