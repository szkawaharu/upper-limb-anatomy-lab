"""Source-side rib tangent diagnostic for free original LAT points. A
closest face signed gradient at SOURCE pose is transported with its bone.
Compare current projection to original depth reserve. This is merely a
local orientation objective, NOT a global signed surface or clinical
boundary; actual all-bone depth and triangle checks remain mandatory."""
import numpy as np
class SourceSide:
 def __init__(self,m,bones):
  self.m=m;self.rows=[];self.pj=[];self.pw=[];self.n=[];self.pr=[];self.indices=[]
  # Ribs are the static target; do not assume other bone-side feasibility.
  for name,k,di,poly,rot,p,rest,target in bones.rows:
   if not name.startswith('R') or not name[1:].isdigit():continue
   x=m.g.X[m.pi[k]];sd=bones.signed(di,x);grad=np.zeros_like(x)
   for j,z in enumerate(x):
    v=[0.,0.,0.];di.EvaluateGradient(z,v);grad[j]=v
   norm=np.linalg.norm(grad,axis=1);sel=norm>1e-10;n=rot.apply(grad[sel]/norm[sel,None]);y=rot.apply(x[sel]-rest)+p;pr=np.einsum('ij,ij->i',n,y)+(target[sel]-sd[sel])/norm[sel]
   self.rows.append((name,len(self.indices),int(sel.sum())));self.indices.extend(k[sel]);self.n.extend(n);self.pr.extend(pr)
  self.indices=np.array(self.indices,int);self.n=np.array(self.n);self.pr=np.array(self.pr);self.pj,self.pw=m.maps[0][4][self.indices],m.maps[0][5][self.indices]
 def metric(self,Y,gradient=False):
  P=np.einsum('ij,ijk->ik',self.pw,Y[self.pj]);z=np.maximum(self.pr-np.einsum('ij,ij->i',self.n,P),0)
  q={'sourceSideWitnesses':len(z),'sourceSideDeficits':int((z>.02).sum()),'sourceSideSeverity':float(np.dot(z,z)),'sourceSideMaxMm':float(z.max(initial=0)),'sourceSideRows':{name:{'points':l,'deficits':int((z[i:i+l]>.02).sum()),'severity':float(np.dot(z[i:i+l],z[i:i+l]))}for name,i,l in self.rows}}
  if not gradient:return q
  return q,self.m.charts[0].scatter(self.pj,self.pw,-2*z[:,None]*self.n)
