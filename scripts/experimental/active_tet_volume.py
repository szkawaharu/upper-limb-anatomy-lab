"""Small active J correction for renderer-float32 guard misses, exact pins."""
import numpy as np

def repair_active_volume(solid, seed, trust=.035, steps=15, limit=6):
    t=solid.tets
    x=np.asarray(seed).copy()
    assert x.shape==solid.rest.shape and np.isfinite(x).all()
    restgrad=np.concatenate([-solid.inverse.sum(1)[:,None,:],solid.inverse],axis=1)
    fixed=np.zeros(len(x),bool); fixed[solid.fixed]=True
    relevant=lambda X:np.linalg.det(solid.edges(X.astype('f4').astype(float))@solid.inverse)
    def rank(j):
        if j.min()<=1e-9:return (len(j)+1,np.inf)
        amount=np.maximum(.95-j,0.)+np.maximum(j-1.05,0.)
        return int(np.count_nonzero(amount)),float(amount@amount)
    hist=[]
    for iteration in range(steps):
        stored=relevant(x)
        score=rank(stored)
        if score[0]==0 or score[0]>limit:break
        current=solid.edges(x)@solid.inverse
        offender=np.flatnonzero((stored<.95)|(stored>1.05))
        offender=sorted(offender,key=lambda i:max(.95-stored[i],stored[i]-1.05),reverse=True)
        found=False
        for i in offender:
            ids=t[i]
            free=~fixed[ids]
            if not np.any(free):continue
            F=current[i]
            J=float(np.linalg.det(F))
            if J<=1e-9:continue
            v=restgrad[i,free]@(J*np.linalg.inv(F))
            norm=float(np.square(v).sum())
            if norm<1e-20:continue
            target=.95025 if stored[i]<.95 else 1.04975
            move=v*((target-J)/norm)
            for a in (1.,.5,.25,.125):
                y=x.copy(); y[ids[free]]+=a*move
                if np.linalg.norm(y-seed,axis=1).max()>trust: continue
                jj=relevant(y)
                if rank(jj)<score:
                    hist.append(dict(step=iteration,element=int(i),freeNodes=ids[free].tolist(),
                                     beforeJ=float(stored[i]),afterJ=float(jj[i]),
                                     remaining=rank(jj)[0]))
                    x=y;found=True;break
            if found:break
        if not found:break
    assert np.array_equal(x[solid.fixed],seed[solid.fixed])
    return x,hist
