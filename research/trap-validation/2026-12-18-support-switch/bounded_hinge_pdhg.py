"""Research-only diagonal PDHG proposals for capped linear inequality residuals.

Minimize sum_i weight_i * max(Ax-b, 0) + mu/2 ||x||^2 under a box
and optional rowwise violation ceilings. The returned finite iterate is a
proposal, never a feasibility/acceptance certificate.
"""
import numpy as np
from scipy.sparse import csr_matrix

def prox_capped_hinge_conjugate(u, sigma, weights, limits):
    """Prox of conjugate of w*positive_part(r)+I(r<=limit)."""
    return np.maximum(np.clip(u,0,weights),u-sigma*limits)

def propose(A,b,w,limit,radius=1.,mu=2e-6,iterations=6000,penalty=2500.):
    A=csr_matrix(A);AT=A.T.tocsr();b=np.asarray(b,float);w=np.asarray(w,float);limit=np.asarray(limit,float)
    assert A.shape[0]==len(b)==len(w)==len(limit) and np.all(w>=0) and np.all(limit>=0)
    rs=np.asarray(abs(A).sum(axis=1)).ravel();cs=np.asarray(abs(A).sum(axis=0)).ravel()
    sigma=.92/np.maximum(rs,1e-7);tau=np.minimum(.92/np.maximum(cs,1e-7),1000.)
    x=np.zeros(A.shape[1]);dual=np.zeros(A.shape[0]);xbar=x.copy();best=np.inf;xbest=x.copy()
    for i in range(iterations):
        dual=prox_capped_hinge_conjugate(dual+sigma*(A@xbar-b),sigma,w,limit)
        nx=np.clip((x-tau*(AT@dual))/(1+mu*tau),-radius,radius);xbar=2*nx-x;x=nx
        if i%50==0 or i==iterations-1:
            res=A@x-b;score=float(np.dot(w,np.maximum(res,0))+.5*mu*np.dot(x,x)+penalty*np.sum(np.maximum(res-limit,0)**2))
            if score<best:best=score;xbest=x.copy()
    return xbest,best

def _test():
    from scipy.optimize import linprog
    # Prox exact regions, including hard cap (limit zero).
    u=np.array([-2.,.4,1.3,4.,2.]);sigma=np.ones(5);w=np.array([1.,1.,1.,1.,0.]);lim=np.array([.5,.5,.5,.5,0.])
    np.testing.assert_allclose(prox_capped_hinge_conjugate(u,sigma,w,lim),[0.,.4,1.,3.5,2.])
    # Contradictory inequalities can have bounded slack, and a hard row is
    # honored; compare with exact linear program.
    A=csr_matrix([[1.,0.],[-1.,0.],[0.,1.],[0.,-1.],[1.,1.]])
    b=np.array([-0.3,-0.3,0.,-0.2,.35]);w=np.array([1.,2.,1.,2.,0.]);lim=np.array([.6,.6,.4,.4,0.])
    x,score=propose(A,b,w,lim,iterations=15000,mu=0.)
    P=np.c_[A.toarray(),-np.eye(len(b))];r=linprog(np.r_[np.zeros(2),w],A_ub=P,b_ub=b,bounds=[(-1.,1.)]*2+[(0,v) for v in lim],method='highs')
    assert r.success
    assert np.max(A@x-b-lim)<2e-5 and abs(np.dot(w,np.maximum(A@x-b,0))-r.fun)<2e-5,(x,r.x,score)
    print('Capped-hinge dual proximal and constrained LP comparison passed')
if __name__=='__main__':_test()
