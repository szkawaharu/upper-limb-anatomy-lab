"""Small strain-aware updates in free neighborhoods; numeric diagnostic only."""
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import spsolve

def improve(solid, base, trust=.12, steps=8):
    Tet=solid.tets
    F0=solid.edges(base)@solid.inverse
    S0=np.linalg.svd(F0,compute_uv=False)
    mask=(S0[:,-1]<.2)|(S0[:,0]>5.)
    if not np.any(mask):return base.copy(),[]
    sel=np.unique(Tet[mask])
    sel=np.intersect1d(solid.free,np.unique(Tet[np.isin(Tet,sel).any(axis=1)]))
    if not len(sel):return base.copy(),[]
    e=np.flatnonzero(np.isin(Tet,sel).any(axis=1))
    lut=np.full(len(base),-1,dtype=int);lut[sel]=np.arange(len(sel))
    slots=lut[Tet[e]]
    ids=slots[:,:,None]*3+np.arange(3)[None,None,:]
    valid=np.broadcast_to((slots>=0)[:,:,None],ids.shape)
    ii=np.broadcast_to(np.arange(len(e))[:,None,None],ids.shape)
    shape=(len(e),len(sel)*3)
    def sparse(data):
        return coo_matrix((data[valid],(ii[valid],ids[valid])),shape=shape).tocsr()
    G=np.concatenate([-solid.inverse[e].sum(1)[:,None,:],solid.inverse[e]],axis=1)
    WV=np.sqrt(.85*solid.weights[e]+.15/len(Tet))
    WS=np.full(len(e),np.sqrt(.85/len(Tet)))
    def evaluate(z,jac=False):
        F=(solid.edges(z)@solid.inverse)[e]
        J=np.linalg.det(F)
        if J.min()<=0:return None
        U,S,Vt=np.linalg.svd(F)
        q=np.log(J);lo=np.minimum(np.log(S[:,-1]/.2),0.);hi=np.maximum(np.log(S[:,0]/5.),0.)
        r=[WV*(q-np.clip(q,np.log(.953),np.log(1.047))),WS*lo,WS*hi]
        v=float(sum(x@x for x in r))
        if not jac:return v
        data=np.einsum('tij,taj->tai',np.linalg.inv(F).transpose(0,2,1),G)
        B=[sparse(data*(WV*np.where(r[0]==0,.35,1.))[:,None,None])]
        for k,active in ((2,lo),(0,hi)):
            a=np.einsum('taj,tj->ta',G,Vt[:,k,:])
            B.append(sparse(a[:,:,None]*U[:,None,:,k]*(WS*(active!=0)/S[:,k])[:,None,None]))
        return v,B,r
    x=base.copy()
    hist=[]
    JL=lambda v:np.linalg.det(solid.edges(v.astype('f4').astype(float))@solid.inverse)
    initial_bad=int(((JL(x)<.95)|(JL(x)>1.05)).sum())
    for it in range(steps):
        a,B,q=evaluate(x,True)
        H=(sum(b.T@b for b in B)+eye(len(sel)*3)*2e-5).tocsc()
        d=spsolve(H,-sum(b.T@v for b,v in zip(B,q))).reshape(-1,3)
        assert np.isfinite(d).all()
        for t in 2.**-np.arange(10):
            y=x.copy();y[sel]+=t*d
            if np.linalg.norm(y[sel]-base[sel],axis=1).max()>trust:continue
            b=evaluate(y)
            if b is None or b>=a:continue
            jj=JL(y)
            if jj.min()<=1e-9 or ((jj<.95)|(jj>1.05)).sum()>initial_bad:continue
            x=y;hist.append((it,float(t),float(a),float(b)));break
        else:break
    assert np.array_equal(base[solid.fixed],x[solid.fixed])
    return x,hist
