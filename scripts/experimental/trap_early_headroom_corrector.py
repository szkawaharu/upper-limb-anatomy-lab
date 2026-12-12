"""Bounded volume-only corrector for pinned tetrahedral diagnostics."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from volumetric_preconditioner import strain_metric_matrix

def headroom_corrector(solid):
    grad=np.concatenate([-solid.inverse.sum(1)[:,None,:],solid.inverse],axis=1)
    free=(solid.free[:,None]*3+np.arange(3)).ravel()
    ids=solid.tets[:,:,None]*3+np.arange(3)[None,None,:]
    ns=len(solid.rest)*3
    # Give tiny elements limited but nonzero influence without ignoring them.
    w=np.sqrt(.9*solid.weights+.1/len(solid.tets))


    def evalj(z):
        return np.linalg.det(solid.edges(z)@solid.inverse)
    def error(J,lower,upper):
        value=np.log(J)
        return w*(value-np.clip(value,lower,upper))
    def correct(seed,trust,target_range,proactive):
        lower,upper=np.log(target_range)
        z=seed.copy()
        H=strain_metric_matrix(solid,seed,0.).tocsc()
        hist=[]
        for i in range(5 if proactive else 12):
            F=solid.edges(z)@solid.inverse
            J=np.linalg.det(F)
            r=error(J,lower,upper)
            old=float(r@r)
            if old < 1e-13 or (not proactive and np.max(np.abs(J-1))<.049):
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
                rr=error(j1,lower,upper)
                score=float(rr@rr)
                if score<old:
                    hist.append([i,float(a),old,score])
                    z=cand
                    break
            else:
                break
        return z,hist

    return correct
