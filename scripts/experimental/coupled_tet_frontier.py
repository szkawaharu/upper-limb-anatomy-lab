"""Repair a coupled neighborhood by constrained least movement, exact pins."""
import numpy as np
from scipy.optimize import minimize

def repair_coupled_volume(solid, seed, trust=.06, limit=20):
    x=np.asarray(seed).copy()
    assert x.shape==solid.rest.shape and np.isfinite(x).all()
    allJ=lambda z:np.linalg.det(solid.edges(z.astype('f4').astype(float))@solid.inverse)
    raw=allJ(x)
    failed=np.flatnonzero((raw<.95)|(raw>1.05))
    info=dict(initialBad=failed.tolist(),maxTrustMm=trust,used=False)
    if not len(failed) or len(failed)>limit or raw.min()<=1e-9:return x,info
    t=solid.tets
    candidates=np.intersect1d(np.unique(t[failed]),solid.free)
    for n in range(4):
        if not len(candidates) or len(candidates)>96: break
        nodes=candidates
        e=np.flatnonzero(np.isin(t,nodes).any(axis=1))
        lookup=np.full(len(x),-1,dtype=int);lookup[nodes]=np.arange(len(nodes))
        ids=lookup[t[e]]
        nr,nc=len(e),len(nodes)*3
        cells=t[e]; inv=solid.inverse[e]
        G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1)
        shape0=x[cells]
        mask=ids>=0
        row=np.broadcast_to(np.arange(nr)[:,None,None],(nr,4,3))[np.broadcast_to(mask[:,:,None],(nr,4,3))]
        col=(ids[:,:,None]*3+np.arange(3)[None,None,:])[np.broadcast_to(mask[:,:,None],(nr,4,3))]
        stored=None; out=None
        def values(v):
            nonlocal stored,out
            if stored is not None and np.array_equal(stored,v):return out
            a=shape0.copy(); a[mask]+=v.reshape(-1,3)[ids[mask]]
            F=(a[:,1:]-a[:,:1]).transpose(0,2,1)@inv
            u,vv,w=F.transpose(2,0,1)
            u0=np.cross(vv,w); v0=np.cross(w,u); w0=np.cross(u,vv)
            c=np.stack((u0,v0,w0),axis=2)
            J=np.einsum('ij,ij->i',u,u0)
            dq=G@c.transpose(0,2,1)
            jac=np.zeros((nr,nc))
            np.add.at(jac,(row,col),dq[mask].ravel())
            out=J,jac
            stored=v.copy()
            return out
        margin=.00018
        c=[dict(type='ineq',
                fun=lambda d:np.concatenate((values(d)[0]-(.95+margin),(1.05-margin)-values(d)[0])),
                jac=lambda d:np.concatenate((values(d)[1],-values(d)[1])))]
        opt=minimize(lambda d:.5*float(d@d),np.zeros(nc),jac=lambda d:d,
                     constraints=c,method='SLSQP',bounds=[(-trust,trust)]*nc,
                     options=dict(ftol=1e-11,maxiter=45))
        d=opt.x.reshape(-1,3)
        q=x.copy();q[nodes]+=d
        mm=float(np.linalg.norm(d,axis=1).max())
        J=allJ(q)
        remain=np.flatnonzero((J<.95)|(J>1.05))
        info.update(dict(round=n,nodes=len(nodes),elements=len(e),optimizerSuccess=bool(opt.success),
                         remaining=remain.tolist(),maxDisplacementMm=mm))
        if np.isfinite(q).all() and J.min()>1e-9 and not len(remain) and mm<=trust:
            assert np.array_equal(q[solid.fixed],seed[solid.fixed])
            info['used']=True
            return q,info
        if not len(remain):
            break
        added=np.intersect1d(np.unique(t[remain]),solid.free)
        nxt=np.union1d(candidates,added)
        if np.array_equal(nxt,candidates):
            # Only grow from the cells still failing, not every active cell.
            nav=np.isin(t,added).sum(axis=1)
            for min_shared in (2,1):
                more=np.intersect1d(np.unique(t[nav>=min_shared]),solid.free)
                nxt=np.union1d(candidates,more)
                if not np.array_equal(nxt,candidates):
                    break
        info['proposedNextNodes']=len(nxt)
        if np.array_equal(nxt,candidates):
            break
        candidates=nxt
    return x,info
