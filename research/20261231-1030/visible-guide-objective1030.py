"""Screen-space soft guide from sampled *actual* newly exposed pale bone
pixels traced to stock LAT and nearby native source triangle. Same source,
fixed camera. Guide matches only projected location, leaves depth governed
by material, contact and guarded slide. Not medical truth."""
from pathlib import Path
import json,numpy as np
class VisibleGuide:
 def __init__(self,m,ch):
  self.m=m;self.ch=ch
  p=Path('../cull1030/visible-correspondence1030.json');r=json.load(open(p));a=[s for s in r['samples'] if s['mode']==m.mode and s['group']==ch.c and s['sourceDistanceMm']<=.5]
  self.count=len(a);self.A=None
  if not a:return
  q=np.asarray([v['nativePoint'] for v in a])/m.g.S;self.target=np.asarray([v['stockPosePoint']for v in a])/m.g.S
  cameras={x['view']:x['r']['camera'] for x in json.load(open('../cull1030/receipt.json'))['boneReferences']}
  axes=[]
  for v in a:
   c=cameras[v['view']];yaw=c['yaw'];pitch=c['pitch'];z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);axes.append(np.eye(3)-np.outer(z,z))
  self.projection=np.array(axes);self.j,self.w=m.g.weights(q,ch.lo,ch.n,m.h)
 def measure(self,Y):
  if not self.count:return {'samples':0,'rmsMm':0.,'squared':0.}
  z=np.einsum('ij,ijk->ik',self.w,Y[self.j])-self.target;v=np.einsum('ijk,ik->ij',self.projection,z);d=np.sum(v*v,1)
  return {'samples':self.count,'rmsMm':float(np.sqrt(d.mean())),'squared':float(d.sum())}
 def objective(self,Y,w):
  if not self.count:return 0.,np.zeros_like(Y)
  z=np.einsum('ij,ijk->ik',self.w,Y[self.j])-self.target;v=np.einsum('ijk,ik->ij',self.projection,z);loss=w*np.sum(v*v)/(self.m.h**2);return float(loss),self.ch.scatter(self.j,self.w,2*w*v/(self.m.h**2))
