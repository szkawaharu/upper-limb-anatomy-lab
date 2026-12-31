"""Area-weighted differentiable stock shape target as a soft diagnostic.
Pins, seams, signed-depth reserve and all contact/material acceptance remain
separate. Reference stock is imperfect, not an anatomical ground truth."""
from pathlib import Path
import numpy as np,json
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
class Guide:
 def __init__(self,m,ch):
  self.m=m;self.ch=ch;z=np.load(Path('../grid1000/stock-shape-guide1030.npz'));self.target=z['target'][ch.ix];self.area=z['area'][ch.ix]
  # Only close correspondence; >.5mm neutral map points (0.11% of area)
  # excluded from guide but still in the actual source/contact tests.
  self.area=self.area*(z['distance'][ch.ix]<=.5)
  j,w=m.g.weights(m.g.X[ch.ix],ch.lo,ch.n,m.h)
  self.A=A=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),ch.N)).tocsr()
  mask=self.area/(m.h*m.h)
  self.K=(A.T@diags(mask)@A).tocsr();self.rhs=A.T@(mask[:,None]*self.target)
  self.const=float(np.sum(mask[:,None]*self.target**2));self.mask=mask
 def measure(self,Y):
  d=self.A@Y-self.target;r=np.einsum('ij,ij->i',d,d)
  return {'rmsMm':float(np.sqrt(np.dot(self.area,r)/self.area.sum())),'area':float(self.area.sum()),'squared':float(np.dot(self.area,r))}
 def objective(self,Y,w):
  Q=self.K@Y;fun=(np.sum(Y*Q)-2*np.sum(Y*self.rhs)+self.const)*w/(self.m.h**2)
  G=2*w*(Q-self.rhs)/(self.m.h**2)
  return float(fun),G

 def seed(self):
  ch=self.ch;N=ch.N;mu=1e-5;lam=.05;K=self.K+lam*ch.Kall+diags(np.full(N,mu));fac=splu(K.tocsc())
  Ct=np.zeros((N,len(ch.V)));Ct[ch.support]=ch.V.T;P=fac.solve(Ct);Sch=ch.V@P[ch.support];cf=cho_factor((Sch+Sch.T)*.5)
  z=fac.solve(self.rhs+lam*ch.Kall@ch.ref+mu*ch.ref);z+=P@cho_solve(cf,ch.d-ch.V@z[ch.support]);return ch.project(z)
