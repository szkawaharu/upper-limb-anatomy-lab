"""Static 90-degree exact candidate patch blend: relative swept triangle 
separation against original three actual moving bone surfaces at that pose.
Not a continuous shoulder trajectory, not a clinical contact proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,struct,subprocess,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
t=P('recovery1229-0300/simultaneous_linear0300.py').read_text()
# load exact raw patch/baselines; stop before relative pair tests.
exec(compile(t[t.index('from pathlib'):t.index('def relative_pair')].replace('save()\n','\n').replace("def save():","def save():"),'exact patch preparation','exec'))
A=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
source=P('recovery1227-2130/work/component_solver2130.py').read_text()
exec(compile(source[source.index('class Bone:'):source.index('bones={')],'original bone geometry','exec'))
bones={k:Bone(k,f,pose['meta']['bones'][k])for k,f in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
out={'scope':'Exact stock-to-patch linear blend at stationary 90-degree joint pose, relative bone triangle separation only. No source rest penetration guarantee.','rows':[],'releaseReady':False}
for k,b in bones.items():
 v=vtk_to_numpy(b.poly.GetPoints().GetData()).astype(float);R=b.rot.apply(v-b.rest)+b.p
 G=vtk_to_numpy(b.poly.GetPolys().GetConnectivityArray()).reshape(-1,3).astype(int)
 assert b.poly.GetNumberOfPolys()==len(G)
 for id,(X,F,Q,Z,aff) in patches.items():
  a0=Q[F[aff]];a1=Z[F[aff]];B=R[G]
  q=candidates(a0,a1,B,B);baseline=[];failp=[];dep=0;n=0;ct=0
  for st in range(0,len(q),1024):
   z=q[st:st+1024];aa=a0[z[:,0]];bb=B[z[:,1]];zz=a1[z[:,0]]
   f,_=cert(aa,aa,bb,bb,max_depth=0);baseline+=np.c_[aff[z[list(f),0]],z[list(f),1]].tolist()
   keep=np.array([i for i in range(len(z)) if i not in f],int);n+=len(keep)
   f2,info=cert(aa[keep],zz[keep],bb[keep],bb[keep]);dep=max(dep,info['maxDepth']);ct+=info['intervalTests'];idx=keep[list(f2)];failp+=np.c_[aff[z[idx,0]],z[idx,1]].tolist()
  row={'id':id,'bone':k,'sweptAABBs':len(q),'baselineUnresolved':len(baseline),'baselineUnresolvedPairs':baseline,'previouslySeparated':n,'newUnresolved':len(failp),'newPairs':failp,'maxDepth':dep,'intervalTests':ct}
  print(row,flush=True);out['rows'].append(row)
out['complete']=len(out['rows'])==6;out['relativePassed']=out['complete'] and all(not x['newUnresolved'] for x in out['rows'])
(W/'simultaneous-bone-linear.json').write_text(json.dumps(out,indent=2));print(out['complete'],out['relativePassed'],flush=True)
