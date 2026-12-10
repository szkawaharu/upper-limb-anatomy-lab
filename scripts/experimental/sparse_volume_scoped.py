"""Sparse bounded L1 projection of a local volume band; exact held vertices."""
import numpy as np
from scipy.sparse import coo_matrix, hstack, vstack
from scipy.optimize import linprog

def repair_volume_lp(solid, seed, trust=.035, direct=True, retain_partial=False, cells=None):
    seed=np.asarray(seed,float)
    x=seed.copy()
    t=solid.tets
    def jstat(z):
        return np.linalg.det(solid.edges(z.astype('f4').astype(float))@solid.inverse)
    scope=np.arange(len(t)) if cells is None else np.asarray(cells,dtype=int)
    log=[]
    for it in range(5):
        j=jstat(x)
        bad=scope[(j[scope]<.95)|(j[scope]>1.05)]
        if not len(bad):
            assert np.array_equal(x[solid.fixed],seed[solid.fixed])
            return x,dict(accepted=True,history=log)
        if j.min()<=0 or len(bad)>200:
            log.append(dict(iteration=it,reason='invalid-or-excess-cells',bad=len(bad),minJ=float(j.min())))
            break
        center=np.unique(t[bad])
        extra=np.isin(t,center).sum(1)>=2
        frontier=np.intersect1d(solid.free,np.union1d(center,np.unique(t[extra])))
        incident=np.intersect1d(solid.free,center)
        allowed=incident if direct else frontier
        if not len(allowed) or len(allowed)>700:
            log.append(dict(iteration=it,reason='vertex-budget',bad=len(bad),direct=len(incident),frontier=len(frontier)))
            break
        touched=np.flatnonzero(np.isin(t,allowed).any(1))
        lookup=np.full(len(x),-1,dtype=int)
        lookup[allowed]=np.arange(len(allowed))
        cell=t[touched];slots=lookup[cell]; inv=solid.inverse[touched]
        v=x[cell]; F=(v[:,1:]-v[:,:1]).transpose(0,2,1)@inv
        a,b,c=F.transpose(2,0,1)
        Cof=np.stack((np.cross(b,c),np.cross(c,a),np.cross(a,b)),axis=2)
        G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1)
        grad=G@Cof.transpose(0,2,1)
        ids=slots[:,:,None]*3+np.arange(3)
        mask=np.broadcast_to((slots>=0)[:,:,None],ids.shape)
        rows=np.broadcast_to(np.arange(len(touched))[:,None,None],ids.shape)
        H=coo_matrix((grad[mask],(rows[mask],ids[mask])),shape=(len(touched),len(allowed)*3)).tocsr()
        # Target inside the existing guard, for rounding and linearization only.
        jj=np.linalg.det(F)
        A=hstack((H,-H),format='csr')
        mat=vstack((A,-A),format='csr')
        rhs=np.r_[1.04978-jj,jj-.95022]
        limit=trust/np.sqrt(3)
        opt=linprog(np.ones(len(allowed)*6),A_ub=mat,b_ub=rhs,
                    bounds=(0,limit),method='highs')
        if not opt.success:
            log.append(dict(iteration=it,bad=len(bad),free=len(allowed),affected=len(touched),status=int(opt.status)))
            break
        d=(opt.x[:H.shape[1]]-opt.x[H.shape[1]:]).reshape(-1,3)
        before=np.maximum(np.maximum(.95-j[scope],j[scope]-1.05),0.)
        old=(float(before.max()),float(before.sum()))
        moves=[]
        for rate in (1.,.5,.25,.125):
            y=x.copy(); y[allowed]+=rate*d
            mm=float(np.linalg.norm(y-seed,axis=1).max())
            if mm>trust:continue
            j2=jstat(y)
            err=np.maximum(np.maximum(.95-j2[scope],j2[scope]-1.05),0.)
            score=(float(err.max()),float(err.sum()))
            if j2.min()>0 and score<old:
                moves.append((score,rate,y,mm,int((err>0).sum())))
        if not moves:
            log.append(dict(iteration=it,bad=len(bad),offending=bad.tolist(),reason='rounding-or-no-improvement'))
            break
        score,rate,x,mm,n=min(moves,key=lambda m:m[0])
        log.append(dict(iteration=it,bad=len(bad),free=len(allowed),affected=len(touched),remaining=n,maxDisplacementMm=mm,rate=rate))
    accepted=bool(((jstat(x)[scope]>=.95)&(jstat(x)[scope]<=1.05)).all())
    assert np.array_equal(x[solid.fixed],seed[solid.fixed])
    j=jstat(x)
    return (x if accepted or retain_partial else seed.copy()),dict(accepted=accepted,history=log,remaining=scope[(j[scope]<.95)|(j[scope]>1.05)].tolist())
