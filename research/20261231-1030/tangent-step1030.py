"""Diagnostic constrained trust-region update. Preserve true pin equations
and near-active material singular/determinant/all-plane area constraints
using linearized sparse inequalities, instead of shrinking a violating
unconstrained step to zero. Independent nonlinear/exact gates remain.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
def lp_direction(m,Y,G,guards,trust=.25,interior=.002):
 # Flatten all charts in matching order; linear coefficients on 3N variables.
 off={c:int(m.offset[i]) for i,c in enumerate(m.charts)}
 N=3*int(m.offset[-1]);ru=[];cu=[];vu=[];rhs=[];re=[];ce=[];ve=[];eq=[]
 def inequality(cols,vals,b):
  ix=len(rhs);cols=np.asarray(cols,int).ravel();vals=np.asarray(vals,float).ravel();ok=np.abs(vals)>1e-15
  ru.extend([ix]*int(ok.sum()));cu.extend(cols[ok]);vu.extend(vals[ok]);rhs.append(float(b))
 def equality(cols,vals,b=0.):
  ix=len(eq);cols=np.asarray(cols,int).ravel();vals=np.asarray(vals,float).ravel();ok=np.abs(vals)>1e-15
  re.extend([ix]*int(ok.sum()));ce.extend(cols[ok]);ve.extend(vals[ok]);eq.append(float(b))
 for c,ch in m.charts.items():
  F=Y[c];J=m.g.J(F,ch.ia,ch.ib,m.h);u,s,v=np.linalg.svd(J,full_matrices=False);det=np.linalg.det(J)
  # Gradient rows for each scalar invariant. Inactive inequalities have
  # ample slack relative to this trust radius; all checked nonlinearly.
  cof=np.stack([np.cross(J[:,:,1],J[:,:,2]),np.cross(J[:,:,2],J[:,:,0]),np.cross(J[:,:,0],J[:,:,1])],axis=2)
  gs=np.stack([u[:,:,i,None]*v[:,None,i,:] for i in range(3)],axis=1)
  vals=[s[:,2],s[:,0],det,s[:,1]*s[:,2],s[:,0]*s[:,1]]
  grads=[gs[:,2],gs[:,0],cof,s[:,2,None,None]*gs[:,1]+s[:,1,None,None]*gs[:,2],s[:,1,None,None]*gs[:,0]+s[:,0,None,None]*gs[:,1]]
  masks=[np.ones(len(J),bool)]*3+[ch.surf,ch.surf]
  for k,(val,grad,mask) in enumerate(zip(vals,grads,masks)):
   # singular min lower / max upper; determinant and plane limits.
   limits=[('lo',.5)]if k in [0,3]else [('hi',2.)]if k in [1,4]else [('lo',.5),('hi',2.)]
   for typ,limit in limits:
    sign=-1 if typ=='lo'else 1
    slack=sign*(limit-val)
    for j in np.flatnonzero(mask&(slack<.12)):
     # A small residual safety reserve, bounded below by zero so already
     # active constraint is not silently tightened to infeasibility.
     A=grad[j].T/m.h*sign
     ia=3*(ch.ia[j]+off[c])[:,None]+np.arange(3);ib=3*(ch.ib[j]+off[c])[:,None]+np.arange(3)
     inequality(np.r_[ia.ravel(),ib.ravel()],np.r_[-A.ravel(),A.ravel()],float(slack[j])-interior)
  # All exact barycentric owner row-space equations must remain unchanged.
  for row in ch.V:
   for k in range(3):equality(3*(ch.support+off[c])+k,row)
  if c in guards:
   guard=guards[c];Z,near,dist,signed=guard.sliding(F)
   for i in range(len(Z)):
    # Both distance to designated patch and signed depth reserve.
    dr=(Z[i]-near[i])/max(dist[i],1e-12);j=guard.pj[i];w=guard.pw[i];cols=(3*(j+off[c])[:,None]+np.arange(3)).ravel()
    inequality(cols,(w[:,None]*dr).ravel(),float(guard.target[i]-dist[i])-interior)
    v0=[0.,0.,0.];guard.fullDi.EvaluateGradient(Z[i],v0);dr=-np.asarray(v0)
    inequality(cols,(w[:,None]*dr).ravel(),float(signed[i]-guard.signedTarget[i])-interior)
 A=coo_matrix((vu,(ru,cu)),shape=(len(rhs),N)).tocsr();E=coo_matrix((ve,(re,ce)),shape=(len(eq),N)).tocsr()
 c=m.flatten(G);scale=max(np.max(np.abs(c)),1e-12);c=c/scale
 r=linprog(c,A_ub=A,b_ub=np.array(rhs),A_eq=E,b_eq=np.array(eq),bounds=(-trust,trust),method='highs',options={'time_limit':25.})
 meta={'success':bool(r.success),'status':int(r.status),'message':str(r.message),'activeRows':len(rhs),'pinEquations':len(eq),'variables':N,'objectiveScale':float(scale)}
 if not r.success and interior>0:
  return lp_direction(m,Y,G,guards,trust,interior=0.)
 if not r.success:return None,meta
 d=r.x;meta.update({'scaledLinearDescent':float(c@d),'maxNodeComponentMm':float(np.abs(d).max()),'pinResidual':float(np.abs(E@d).max(initial=0)),'maxLinearViolation':float(np.max(A@d-np.asarray(rhs),initial=0))})
 return d,meta
