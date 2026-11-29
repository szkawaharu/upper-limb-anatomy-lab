"""Conservative interval separation screen for piecewise-linear vertices.
For a fixed axis, all nine cross-vertex differences are affine in time.
Positive gaps at both endpoints certify separation throughout the interval.
Axes are proposed at midpoint; unresolved intervals are bisected. Floating
point safety margin, not exact-arithmetic CCD. Shared-feature pairs excluded.
"""
import numpy as np
from rtree.index import Index,Property

EPS=1e-8

def axes_at(A,B):
    ea=np.roll(A,-1,axis=1)-A;eb=np.roll(B,-1,axis=1)-B
    na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
    axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1)
    norms=np.linalg.norm(axes,axis=2)
    valid=norms>1e-18
    unit=np.divide(axes,norms[:,:,None],out=np.zeros_like(axes),where=valid[:,:,None])
    return unit,valid

def oriented_gaps(A,B,axes):
    origin=A[:,0,None]
    a=np.einsum('nvi,nki->nvk',A-origin,axes);b=np.einsum('nvi,nki->nvk',B-origin,axes)
    return b.min(1)-a.max(1),a.min(1)-b.max(1)

def certify_batch(A0,A1,B0,B1,max_depth=12):
    n=len(A0);assert A0.shape==A1.shape==B0.shape==B1.shape==(n,3,3)
    assert all(np.isfinite(v).all() for v in (A0,A1,B0,B1))
    failed={};tested=0;deepest=0;min_certificate=np.inf
    def visit(ids,lo,hi,depth):
        nonlocal tested,deepest,min_certificate
        if not len(ids):return
        ids=np.array([i for i in ids if int(i) not in failed],dtype=int)
        if not len(ids):return
        tested+=len(ids);deepest=max(deepest,depth)
        def at(t):
            return A0[ids]+t*(A1[ids]-A0[ids]),B0[ids]+t*(B1[ids]-B0[ids])
        Al,Bl=at(lo);Ar,Br=at(hi);Am,Bm=at((lo+hi)*.5)
        axes,valid=axes_at(Am,Bm)
        gl,hl=oriented_gaps(Al,Bl,axes);gr,hr=oriented_gaps(Ar,Br,axes)
        margin=np.where(valid,np.maximum(np.minimum(gl,gr),np.minimum(hl,hr)),-np.inf).max(1)
        ok=margin>EPS
        if ok.any():min_certificate=min(min_certificate,float(margin[ok].min()))
        gm,hm=oriented_gaps(Am,Bm,axes)
        mid_gap=np.where(valid,np.maximum(gm,hm),-np.inf).max(1)
        # Absence of a positive midpoint separator is an unresolved candidate,
        # not a claim of intersection. Do not accept it.
        stop=(~ok)&((mid_gap<=EPS)|(depth>=max_depth))
        for k in np.flatnonzero(stop):
            failed[int(ids[k])]={'interval':[lo,hi],'depth':depth,'midpointGapMm':float(mid_gap[k]) if np.isfinite(mid_gap[k]) else None,'reason':'midpoint-not-separated' if mid_gap[k]<=EPS else 'subdivision-limit'}
        pending=ids[(~ok)&(~stop)]
        if len(pending):
            mid=(lo+hi)*.5
            visit(pending,lo,mid,depth+1);visit(pending,mid,hi,depth+1)
    visit(np.arange(n),0.,1.,0)
    return failed,{'intervalTests':tested,'maxDepth':deepest,'minCertifiedProjectionGapMm':None if not np.isfinite(min_certificate) else min_certificate}

def screen_linear_motion(start,end,faces,max_depth=12):
    assert start.shape==end.shape and np.isfinite(start).all() and np.isfinite(end).all()
    x=start[faces];y=end[faces]
    lo=np.minimum(x.min(1),y.min(1));hi=np.maximum(x.max(1),y.max(1))
    prop=Property();prop.dimension=3
    tree=Index(((i,tuple(np.r_[lo[i],hi[i]]),None) for i in range(len(faces))),properties=prop)
    pairs=[];unresolved=[];candidate_count=0;shared_count=0;tests=0;depth=0;gap=np.inf
    def consume(rows):
        nonlocal candidate_count,shared_count,tests,depth,gap
        if not rows:return
        ij=np.asarray(rows,dtype=int)
        shared=np.any(faces[ij[:,0],:,None]==faces[ij[:,1],None,:],axis=(1,2))
        shared_count+=int(shared.sum());ij=ij[~shared];candidate_count+=len(ij)
        if not len(ij):return
        failures,info=certify_batch(x[ij[:,0]],y[ij[:,0]],x[ij[:,1]],y[ij[:,1]],max_depth)
        tests+=info['intervalTests'];depth=max(depth,info['maxDepth'])
        if info['minCertifiedProjectionGapMm'] is not None:gap=min(gap,info['minCertifiedProjectionGapMm'])
        unresolved.extend({'pair':ij[i].tolist(),**v} for i,v in failures.items())
    for i in range(len(faces)):
        pairs.extend((i,j) for j in tree.intersection(tuple(np.r_[lo[i]-EPS,hi[i]+EPS])) if j>i)
        if len(pairs)>=2048:consume(pairs);pairs=[]
    consume(pairs);tree.close()
    return {'nonadjacentSweptAabbCandidates':candidate_count,'sharedFeaturePairsExcluded':shared_count,'intervalTests':tests,'maxDepth':depth,'minCertifiedProjectionGapMm':None if not np.isfinite(gap) else gap,'unresolvedCount':len(unresolved),'unresolved':unresolved,'allNonadjacentPairsSeparatedByScreen':not unresolved,'numericalMarginMm':EPS,'motion':'linear vertex interpolation only','exactArithmeticCertified':False,'sharedFeatureMotionCertified':False}
