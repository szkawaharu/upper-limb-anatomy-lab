"""Research-only dimensionless trust-box minimax proposal.
Physical coordinate limits are explicitly preserved. Returned iterates are
approximate; caller must run the unchanged nonlinear and independent gates.
"""
import numpy as np
from scipy.sparse import csr_matrix,vstack,hstack

def propose(A,b,S,sb,physical_cap,iterations=20000,lam_upper=1.2,lamcost=5.,slack_scale=1.,mu=0.):
    A=csr_matrix(A,dtype=float);S=csr_matrix(S,dtype=float)
    b=np.asarray(b,float);sb=np.asarray(sb,float);cap=np.asarray(physical_cap,float)
    assert A.shape==(len(b),len(cap)) and S.shape==(len(sb),len(cap))
    assert np.all(np.isfinite(cap)) and np.all(cap>=0) and slack_scale>0 and lam_upper>0
    # Frozen coordinates have exactly zero capability, never a numerical floor.
    cols=np.flatnonzero(cap>0)
    C=A[:,cols].multiply(cap[cols]).tocsr();R=S[:,cols].multiply(cap[cols]).tocsr()
    P=vstack([C,R],format='csr');rhs=np.r_[b,sb];n=len(cols)
    # Slack variable may be rescaled independently: lambda = slack_scale*l.
    lam=csr_matrix(np.r_[-np.ones(len(b))*slack_scale,np.zeros(len(sb))][:,None])
    AA=hstack([P,lam],format='csr');AT=AA.T.tocsr()
    sigma=.92/np.maximum(np.asarray(abs(AA).sum(1)).ravel(),1e-7)
    tau=np.minimum(.92/np.maximum(np.asarray(abs(AA).sum(0)).ravel(),1e-7),1000.)
    x=np.r_[np.zeros(n),min(1.,lam_upper)/slack_scale]
    bar=x.copy();dual=np.zeros(AA.shape[0]);best=np.inf;xb=x.copy()
    for k in range(iterations):
        dual=np.maximum(dual+sigma*(AA@bar-rhs),0.)
        z=x-tau*(AT@dual)
        z[:-1]=np.clip(z[:-1]/(1+mu*tau[:-1]),-1.,1.)
        z[-1]=np.clip(z[-1]-tau[-1]*lamcost*slack_scale,0.,lam_upper/slack_scale)
        bar=2*z-x;x=z
        if k%100==0 or k==iterations-1:
            residual=P@x[:-1]-rhs
            peak=float(np.maximum(residual[:len(b)],0).max(initial=0.))
            hard=float(np.maximum(residual[len(b):],0).max(initial=0.))
            score=peak+100*hard+1e-6*np.maximum(residual[:len(b)],0).sum()
            if score<best:best=score;xb=x.copy()
    q=np.zeros(len(cap));q[cols]=xb[:-1]*cap[cols]
    return q,float(xb[-1]*slack_scale),best

def _test():
    from scipy.optimize import linprog
    # Anisotropic displacement limits and a zero-capacity variable. The
    # transformed problem is mathematically identical to physical bounds.
    cap=np.array([.001,10.,0.,.03])
    B=np.array([[1.,0.,0.,0.],[-1.,0.,0.,0.],[0.,1.,0.,0.],[0.,-1.,0.,0.],[0.,0.,8.,1.],[0.,0.,8.,-1.]])
    A=B.copy(); A[:,[0,1,3]]/=cap[[0,1,3]]
    b=np.array([-.3,-.3,0.,-.4,-.1,-.3])
    S=np.array([[1/cap[0],1/cap[1],0.,0.]])
    sb=np.array([.1]);AA=np.r_[np.c_[A,-np.ones(len(b))],np.c_[S,np.zeros(len(sb))]]
    # Independent LP solves dimensionless but physically equivalent using explicit box.
    C=np.r_[np.c_[B,-np.ones(len(b))],np.c_[S*cap,np.zeros(len(sb))]]
    ref=linprog([0.,0.,0.,0.,1.],A_ub=C,b_ub=np.r_[b,sb],bounds=[(-1,1),(-1,1),(0,0),(-1,1),(0,1.2)],method='highs')
    assert ref.success
    for sc in (.25,1.,4.):
        x,l,score=propose(A,b,S,sb,cap,iterations=32000,lamcost=2.,slack_scale=sc)
        assert np.all(np.abs(x)<=cap) and x[2]==0
        assert abs(max(0.,float((A@x-b).max()))-ref.fun)<2e-5,(sc,x,score,l)
        assert max(0.,float((S@x-sb).max()))<2e-5,(sc,x,score)
    print('Normalized trust box matches independent minimax LP under three slack scales; frozen coordinate exact.')
if __name__=='__main__':_test()
