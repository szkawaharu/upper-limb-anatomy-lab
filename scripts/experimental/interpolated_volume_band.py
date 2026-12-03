"""Offline path-dependent local-volume inequalities at fixed interpolation times.
Activation is driven by the full interval certificate, not by muscle identity.
The final continuous cubic guard remains mandatory; samples alone are not proof.
This is a numerical path regularizer, not a physiological material law.
"""
import numpy as np
from scipy.sparse import diags
from local_volume_constraints import log_volume_jacobian

class InterpolatedVolumeBand:
    def __init__(self,solid,reference,cells,t,rho,multipliers=None):
        self.solid=solid
        self.reference=np.asarray(reference,float).copy()
        self.cells=np.asarray(cells,dtype=int)
        self.t=float(t);self.rho=float(rho)
        assert self.reference.shape==solid.rest.shape and np.isfinite(self.reference).all()
        assert 0<self.t<1 and np.isfinite(rho) and rho>0
        assert self.cells.ndim==1 and len(self.cells)>0
        assert np.all(self.cells>=0) and np.all(self.cells<len(solid.tets))
        assert len(np.unique(self.cells))==len(self.cells)
        self.weights=np.maximum(solid.weights[self.cells],1/len(solid.tets))
        self.multipliers=np.zeros((2,len(self.cells))) if multipliers is None else np.asarray(multipliers,float).copy()
        assert self.multipliers.shape==(2,len(self.cells)) and np.isfinite(self.multipliers).all() and np.all(self.multipliers>=0)
        self.cached_nodes=None
    def state(self,x):
        if self.cached_nodes is None or not np.array_equal(self.cached_nodes,x):
            z=(1-self.t)*self.reference+self.t*x
            c,A=log_volume_jacobian(self.solid,z,self.cells)
            p=np.maximum(0,self.multipliers+self.rho*np.stack([np.log(.955)-c,c-np.log(1.045)]))
            self.cached_nodes=x.copy();self.cached=(c,A*self.t,p)
        return self.cached
    def evaluate(self,x,gradient=True):
        try:_,A,p=self.state(x)
        except ValueError:
            if gradient:raise
            return np.inf,None
        e=float(np.sum(self.weights[None,:]*(p*p-self.multipliers*self.multipliers))/(2*self.rho))
        g=(A.T@(self.weights*(p[1]-p[0]))).reshape(x.shape) if gradient else None
        return e,g
    def hessian(self,x):
        _,A,p=self.state(x)
        return A.T@diags(self.rho*self.weights*np.sum(p>0,axis=0))@A
    def update(self,x):
        return self.state(x)[2].copy()
    def updated_gradient(self,x):
        _,A,p=self.state(x)
        return (A.T@(self.weights*(p[1]-p[0]))).reshape(x.shape)

def synthetic():
    from volumetric_reference import Solid
    p=np.array([[0.,0,0],[1,0,0],[0,1,0],[0,0,1]])
    solid=Solid(p,np.array([[0,1,2,3]]),np.array([0]))
    x=p.copy();x[1,0]=1.4
    band=InterpolatedVolumeBand(solid,p,[0],.5,300.)
    E,g=band.evaluate(x)
    assert E>0 and np.allclose(g,band.updated_gradient(x))
    d=np.random.default_rng(77).normal(size=x.shape)
    h=1e-6
    numeric=(band.evaluate(x+h*d,False)[0]-band.evaluate(x-h*d,False)[0])/(2*h)
    assert np.isclose(numeric,np.sum(g*d),rtol=1e-7,atol=1e-8)
    H=band.hessian(x)
    assert np.allclose(H.toarray(),H.toarray().T)
    assert float(d.ravel()@H@d.ravel())>=-1e-10
    y=p.copy();y[1,0]=-3
    assert np.isinf(band.evaluate(y,False)[0])
    assert band.evaluate(p,False)[0]==0
    print('PASS path volume term: chain-rule gradient, PSD metric, invalid trial rejection, neutral zero')
if __name__=='__main__':synthetic()
