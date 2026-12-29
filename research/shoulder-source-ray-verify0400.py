"""Independent all-triangle orthographic intersection of source-local
rays, including every possible projected triangle; compare OBBTree."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
R=Path('research');s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
O=Path('/tmp/shoulder0400');old=json.load(open(O/'source-ray0400.json'));X,Y,F,C=reg['trap'];q=np.load(R/'20261230-0330/shoulder-provenance0330.npz')
yaw=5.497787143782138;pitch=.075;direction=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)])
results=[]
for bone in ['clavicle','humerus','scapula']:
 rig=cfg['rig'][bone];rot=Rotation.from_quat(rig['q']);d=rot.inv().apply(direction);u=np.cross([0,1,0],d);u/=N(u);v=np.cross(d,u)
 p=np.c_[X@u,X@v,X@d];t=p[F];c=t[:,:,:2].mean(1);rad=np.linalg.norm(t[:,:,:2]-c[:,None,:],axis=2).max(1);tree=cKDTree(c)
 ids=np.flatnonzero(q['names'][q['newID']]==bone);rows=[]
 for i in ids:
  x=rot.inv().apply(q['newPoint'][i]-rig['p'])/S+np.array(rig['rest'])/S;p0=np.array([x@u,x@v,x@d])
  ids2=np.asarray(tree.query_ball_point(p0[:2],rad.max()+1e-9),int);ok=np.linalg.norm(c[ids2]-p0[:2],axis=1)<=rad[ids2]+1e-9;ids2=ids2[ok];a=t[ids2]
  e=a[:,1,:2]-a[:,0,:2];f=a[:,2,:2]-a[:,0,:2];delta=p0[:2]-a[:,0,:2];den=e[:,0]*f[:,1]-e[:,1]*f[:,0];valid=abs(den)>1e-12
  with np.errstate(divide='ignore',invalid='ignore'):
   w1=(delta[:,0]*f[:,1]-delta[:,1]*f[:,0])/den;w2=(e[:,0]*delta[:,1]-e[:,1]*delta[:,0])/den;w0=1-w1-w2;z=w0*a[:,0,2]+w1*a[:,1,2]+w2*a[:,2,2]-p0[2]
  sel=valid&(w0>=-1e-10)&(w1>=-1e-10)&(w2>=-1e-10)&(z>=-1e-7)&(z<=60+1e-7)
  near=z[sel];rr=old['rows'][i];n=len(near);first=float(near.min()) if n else None
  oldFirst=rr.get('neutralFirstCrossMm');err=abs(first-oldFirst) if oldFirst is not None and first is not None else None
  rows.append({'witness':int(i),'count':n,'firstMm':first,'oldCount':rr['neutralRayCrossings'],'oldFirstMm':oldFirst,'firstDifferenceMm':err,'match':bool((n>0)==(oldFirst is not None) and (err is None or err<.001))})
 results.append({'bone':bone,'count':len(rows),'covered':sum(r['count']>0 for r in rows),'oldCovered':sum(r['oldCount']>0 for r in rows),'matched':sum(r['match']for r in rows),'maxDifferenceMm':max((r['firstDifferenceMm']for r in rows if r['firstDifferenceMm'] is not None),default=0),'rows':rows})
out={'scope':__doc__,'originalRaySHA':H((O/'source-ray0400.json').read_bytes()),'results':results,'releaseReady':False};(O/'source-ray-verify0400.json').write_text(json.dumps(out,indent=2));print(json.dumps([{k:v for k,v in r.items()if k!='rows'}for r in results],indent=2),flush=True)
