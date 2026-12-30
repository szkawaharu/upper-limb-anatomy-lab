"""Independent closed-source bone signed-distance sampling, no triangle
interior/continuous proof. Original vertex+edge midpoint+face centroid.
All candidate transforms share original GH pivot; source rotations and
manual axial input are from the independently checked model."""
import importlib.util,sys
sp=importlib.util.spec_from_file_location('s','work0730/ac-source0730.py');z=importlib.util.module_from_spec(sp);sp.loader.exec_module(z)
from pathlib import Path
import numpy as np,json
from scipy.spatial.transform import Rotation as R
O=Path('work0800/results');scale=z.S;N=lambda a:np.linalg.norm(a,axis=-1);plane=int(sys.argv[1]);grid=json.load(open(O/'gh-transport-grid0800.json'))['rows'];rows=[x for x in grid if x['mode']=='transportNeutral'and x['landmark']=='AC'and x['plane']==plane]
a=json.load(open('work0730/results/rig-grid0730.json'));gh=np.array(a['fixture']['landmarks']['GH'])/scale-z.ac
ds={k:z.part(k)for k in ['scapula','humerus','clavicle']};sets=[]
# Whole source surface sample sets, exact AABB filter when evaluating.
for k,l in [('scapula','humerus'),('humerus','scapula'),('clavicle','humerus'),('humerus','clavicle')]:
 X,F,E,_,_=ds[k];x=z.samples(X,F,E);Y=ds[l][0];lo,hi=Y.min(0),Y.max(0);di=ds[l][-1]
 def dep(v):
  m=np.all((v>=lo)&(v<=hi),1);d=np.zeros(len(v));d[m]=np.maximum(-z.dist(di,v[m]),0);return d
 src=dep(x);sets.append((k,l,x,src,di,lo,hi))
def pose(b,k,x):
 q=b[k];return R.from_quat(q['q']).apply(x-(np.array(q['rest'])/scale-z.ac))+(np.array(q['p'])/scale-z.ac)
def inv(b,k,x):
 q=b[k];return R.from_quat(q['q']).inv().apply(x-(np.array(q['p'])/scale-z.ac))+(np.array(q['rest'])/scale-z.ac)
def calc(b,k,l,x,di,lo,hi):
 xx=inv(b,l,pose(b,k,x));m=np.all((xx>=lo)&(xx<=hi),1);d=np.zeros(len(xx));d[m]=np.maximum(-z.dist(di,xx[m]),0);return d
out=[]
for r in rows:
 q=[]
 for k,l,x,src,di,lo,hi in sets:
  b0=calc(r['baseBones'],k,l,x,di,lo,hi);b1=calc(r['bones'],k,l,x,di,lo,hi);e0=b0-src;e1=b1-src
  q.append({'pair':[k,l],'samples':len(x),'sourceMaxDepthMm':float(src.max(initial=0)),'stockMaxDepthMm':float(b0.max(initial=0)),'candidateMaxDepthMm':float(b1.max(initial=0)),'stockNewOver01':int((e0>.1).sum()),'candidateNewOver01':int((e1>.1).sum()),'candidateAnyInside':int((b1>0).sum()),'worseFromStock':int((e1>np.maximum(.1,e0)+1e-6).sum())})
 out.append({'angle':r['angle'],'plane':plane,'rows':q})
 print(plane,r['angle'],[(v['pair'],v['stockMaxDepthMm'],v['candidateMaxDepthMm'])for v in q],flush=True)
 (O/f'gh-neutral-depth-p{plane}0800.json').write_text(json.dumps(out,separators=(',',':')))
