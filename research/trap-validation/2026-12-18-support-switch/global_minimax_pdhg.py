"""Research-only bounded linear minimax proposals with a shared slack scalar.

The return value is an approximate iterate, not an acceptance certificate.
"""
import numpy as np
from scipy.sparse import csr_matrix,vstack,hstack
def propose(A,b,S,sb,radius=1.,iterations=15000,lam_upper=1.2,lamcost=10.,mu=1e-6):
    A=csr_matrix(A);S=csr_matrix(S);b=np.asarray(b,float);sb=np.asarray(sb,float)
    assert A.shape[1]==S.shape[1] and A.shape[0]==len(b) and S.shape[0]==len(sb)
    n=A.shape[1];P=vstack([A,S],format='csr');rhs=np.r_[b,sb]
    col=csr_matrix(np.r_[-np.ones(len(b)),np.zeros(len(sb))][:,None]);AA=hstack([P,col],format='csr');AT=AA.T.tocsr()
    rs=np.asarray(abs(AA).sum(axis=1)).ravel();cs=np.asarray(abs(AA).sum(axis=0)).ravel()
    sigma=.92/np.maximum(rs,1e-7);tau=np.minimum(.92/np.maximum(cs,1e-7),1000.)
    x=np.r_[np.zeros(n),min(1.,lam_upper)];dual=np.zeros(AA.shape[0]);bar=x.copy();best=np.inf;xb=x.copy()
    for i in range(iterations):
        dual=np.maximum(dual+sigma*(AA@bar-rhs),0.)
        y=x-tau*(AT@dual);y[:-1]=np.clip(y[:-1]/(1+mu*tau[:-1]),-radius,radius);y[-1]=np.clip(y[-1]-tau[-1]*lamcost,0,lam_upper)
        bar=2*y-x;x=y
        if i%50==0 or i==iterations-1:
            rr=P@x[:-1]-rhs;peak=max(float(rr[:len(b)].max()),0.);sat=max(float(rr[len(b):].max()),0.) if len(sb) else 0.
            score=peak+100*sat+1e-6*np.sum(np.maximum(rr[:len(b)],0))+.5*mu*np.dot(x[:-1],x[:-1])/lamcost
            if score<best:best=score;xb=x.copy()
    return xb[:-1],float(xb[-1]),best

def _test():
    from scipy.optimize import linprog
    A=np.array([[1.,0.],[-1.,0.],[0.,1.],[0.,-1.]])
    b=np.array([-.3,-.3,.0,-.4]);S=np.array([[1.,1.]]);sb=np.array([.1])
    p=np.r_[np.c_[A,-np.ones(len(b))],np.c_[S,np.zeros(len(sb))]]
    ref=linprog([0.,0.,1.],A_ub=p,b_ub=np.r_[b,sb],bounds=[(-1,1),(-1,1),(0,1.2)],method='highs')
    assert ref.success
    x,lam,obj=propose(A,b,S,sb,lamcost=2.,mu=0.,iterations=20000)
    assert abs(max(np.max(A@x-b),0)-ref.fun)<2e-5,(x,ref.x,obj,lam)
    assert np.max(S@x-sb)<2e-5
    print('Shared-slack minimax PDHG agrees with independent LP reference')
if __name__=='__main__':_test()
