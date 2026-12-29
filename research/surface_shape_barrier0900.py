"""Research-only surface shape barrier on the original positive-material surface.
All original vertices and faces remain in the model; nonvolumetric disconnected sheets
have their already prescribed skinning motion and separate explicit QA, not a material penalty.
No anatomical or clinical validation. Angle/contact/volume acceptance is independent.
"""
import numpy as np
def norm(x):return np.linalg.norm(x,axis=-1)
def penalty(r):
 # Differentiable squared hinge outside the unchanged 0.5–2.0 shape ratio.
 e=1e-8;l=.5*np.log(r*r+e*e);t=np.log(2.);z=np.maximum(l-t,0.)-np.maximum(-t-l,0.)
 return .5*z*z,z*r/(r*r+e*e)
class SurfaceShapeBarrier:
 def __init__(self,d,sheetFaces=None):
  V=d['V'];F=d['F'];sheet=np.zeros(len(F),bool)if sheetFaces is None else np.asarray(sheetFaces,bool)
  self.F=d['vid'][F[~sheet]];Lf=F[~sheet];self.a0=norm(np.cross(V[Lf[:,1]]-V[Lf[:,0]],V[Lf[:,2]]-V[Lf[:,0]]))/2
  # Positive-measure original material surface only; do not erase degenerate input.
  assert (self.a0>0).all()
  eu=np.sort(Lf[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);E,ix=np.unique(eu,axis=0,return_inverse=True)
  self.E=d['vid'][E];self.len0=norm(V[E[:,1]]-V[E[:,0]]);assert (self.len0>0).all()
  self.ew=np.zeros(len(E));np.add.at(self.ew,ix,np.repeat(self.a0/3.,3))
 def energy_grad(self,X,g,kFace=20.,kEdge=20.):
  A=X[self.F];u=A[:,1]-A[:,0];v=A[:,2]-A[:,0];cross=np.cross(u,v);cl=norm(cross);n=cross/np.maximum(cl,1e-30)[:,None];a=cl/2
  phi,dp=penalty(a/self.a0);val=kFace*np.sum(self.a0*phi);coef=kFace*dp*.5
  f1=coef[:,None]*np.cross(v,n);f2=coef[:,None]*np.cross(n,u);f0=-f1-f2;np.add.at(g,self.F.ravel(),np.stack([f0,f1,f2],axis=1).reshape(-1,3))
  d=X[self.E[:,1]]-X[self.E[:,0]];le=norm(d);phi,dp=penalty(le/self.len0);val+=kEdge*np.sum(self.ew*phi);f=(kEdge*self.ew*dp/self.len0/np.maximum(le,1e-30))[:,None]*d
  np.add.at(g,self.E[:,0],-f);np.add.at(g,self.E[:,1],f)
  return float(val)

