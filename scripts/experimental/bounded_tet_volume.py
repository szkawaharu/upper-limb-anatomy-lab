"""Bounded volume-only corrector for pinned tetrahedral diagnostics."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from volumetric_preconditioner import strain_metric_matrix

def make_volume_corrector(solid,acceptance_margin=0.):
    assert 0. <= acceptance_margin < .004
    grad=np.concatenate([-solid.inverse.sum(1)[:,None,:],solid.inverse],axis=1)
    free=(solid.free[:,None]*3+np.arange(3)).ravel()
    ids=solid.tets[:,:,None]*3+np.arange(3)[None,None,:]
    ns=len(solid.rest)*3
    # Give tiny elements limited but nonzero influence without ignoring them.
    w=np.sqrt(.9*solid.weights+.1/len(solid.tets))
    lower,upper=np.log([.958,1.042])

    def evalj(z):
        return np.linalg.det(solid.edges(z)@solid.inverse)
    def error(J):
        value=np.log(J)
        return w*(value-np.clip(value,lower,upper))
    def correct(seed,trust):
        z=seed.copy()
        H=strain_metric_matrix(solid,seed,0.).tocsc()
        hist=[]
        for i in range(12):
            F=solid.edges(z)@solid.inverse
            J=np.linalg.det(F)
            r=error(J)
            old=float(r@r)
            if ((J<.95+acceptance_margin)|(J>1.05-acceptance_margin)).sum()==0:
                break
            invT=np.linalg.inv(F).transpose(0,2,1)
            data=np.einsum('tij,taj->tai',invT,grad)*w[:,None,None]
            active=(r!=0)
            # Keep light damping for previously healthy elements.
            data[~active]*=.2
            B=coo_matrix((data.ravel(),(np.broadcast_to(np.arange(len(J))[:,None,None],ids.shape).ravel(),
                                         ids.ravel())),shape=(len(J),ns)).tocsr()[:,free]
            A=(B.T@B+0.01*H).tocsc()
            delta=splu(A,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.).solve(-(B.T@r)).reshape(-1,3)
            assert np.isfinite(delta).all()
            cap=min(1.,trust/max(np.linalg.norm(delta,axis=1).max(),1e-30))
            for a in cap*2.**-np.arange(11):
                cand=z.copy()
                cand[solid.free]+=a*delta
                if np.linalg.norm(cand-seed,axis=1).max()>trust:
                    continue
                j1=evalj(cand)
                if j1.min()<=1e-9:
                    continue
                rr=error(j1)
                score=float(rr@rr)
                if score<old:
                    hist.append([i,float(a),old,score])
                    z=cand
                    break
            else:
                break
        return z,hist

    return evalj,correct
