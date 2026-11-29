"""Conservative shared-feature separation certificates for linear vertices.
Shared vertex: fixed normal through moving shared vertex; four signed rays
must stay strictly on opposite sides. Shared edge: moving normal perpendicular
to moving edge; quadratic signed heights are bounded by Bernstein controls.
An unresolved pair is NOT accepted or asserted to intersect.
"""
import numpy as np
from itertools import combinations

EPS=1e-8
def unit(a):
    d=np.linalg.norm(a,axis=-1,keepdims=True)
    return np.divide(a,d,out=np.zeros_like(a),where=d>1e-18)

def vertex_margin(s0,s1,a0,a1,b0,b1):
    # Signed rays from the common vertex. A negative, B positive.
    v0=np.concatenate([s0[:,None]-a0,b0-s0[:,None]],axis=1)
    v1=np.concatenate([s1[:,None]-a1,b1-s1[:,None]],axis=1)
    u=unit((v0+v1)*.5)
    candidates=[u,u.sum(1)[:,None]]
    candidates.append(np.stack([u[:,i]+u[:,j] for i,j in combinations(range(4),2)],axis=1))
    # A closest point of a convex hull of signed unit rays is supported
    # by a vertex, edge, or face. Face normals supply additional proposals.
    n=np.stack([np.cross(u[:,j]-u[:,i],u[:,k]-u[:,i]) for i,j,k in combinations(range(4),3)],axis=1)
    candidates.extend([n,-n])
    axes=unit(np.concatenate(candidates,axis=1))
    g0=np.einsum('nri,nki->nrk',v0,axes).min(1)
    g1=np.einsum('nri,nki->nrk',v1,axes).min(1)
    return np.minimum(g0,g1).max(1)

def edge_margin(s0,s1,a0,a1,b0,b1):
    e0=s0[:,1]-s0[:,0];e1=s1[:,1]-s1[:,0]
    av0=a0-s0[:,0];av1=a1-s1[:,0];bv0=b0-s0[:,0];bv1=b1-s1[:,0]
    e=(e0+e1)*.5;eu=unit(e)
    av=(av0+av1)*.5;bv=(bv0+bv1)*.5
    ap=av-(av*eu).sum(1)[:,None]*eu
    bp=bv-(bv*eu).sum(1)[:,None]*eu
    normal=unit(unit(bp)-unit(ap))
    w=np.cross(normal,eu)
    n0=np.cross(e0,w);n1=np.cross(e1,w)
    # n(t) dot v(t) is quadratic; the middle Bernstein control
    # is half the sum of the two mixed endpoint dot products.
    def controls(v0,v1):
        return np.stack([(n0*v0).sum(1),.5*((n0*v1).sum(1)+(n1*v0).sum(1)),(n1*v1).sum(1)],axis=1)
    c=np.concatenate([-controls(av0,av1),controls(bv0,bv1)],axis=1)
    # Normalize by a bound on |n(t)|, to interpret margin in mm.
    bound=np.maximum(np.linalg.norm(n0,axis=1),np.linalg.norm(n1,axis=1))
    return np.divide(c.min(1),bound,out=np.full(len(bound),-np.inf),where=bound>1e-18)

def certify_shared(start,end,shared,only_a,only_b,max_depth=12):
    count=len(shared);assert shared.shape[1] in (1,2)
    k=shared.shape[1]
    assert only_a.shape==only_b.shape==(count,3-k)
    failed={};tests=0;deepest=0;minimum=np.inf
    def visit(ids,lo,hi,depth):
        nonlocal tests,deepest,minimum
        ids=np.array([i for i in ids if int(i) not in failed],dtype=int)
        if not len(ids):return
        tests+=len(ids);deepest=max(deepest,depth)
        def at(t,indices):
            p=start[indices[ids]];q=end[indices[ids]]
            return p+t*(q-p)
        s0,s1=at(lo,shared),at(hi,shared)
        a0,a1=at(lo,only_a),at(hi,only_a)
        b0,b1=at(lo,only_b),at(hi,only_b)
        if k==1:
            gap=vertex_margin(s0[:,0],s1[:,0],a0,a1,b0,b1)
        else:
            gap=edge_margin(s0,s1,a0[:,0],a1[:,0],b0[:,0],b1[:,0])
        ok=gap>EPS
        if ok.any():minimum=min(minimum,float(gap[ok].min()))
        remain=ids[~ok]
        if depth>=max_depth:
            for i in remain:failed[int(i)]={'interval':[lo,hi],'depth':depth}
        elif len(remain):
            mid=(lo+hi)*.5
            visit(remain,lo,mid,depth+1);visit(remain,mid,hi,depth+1)
    visit(np.arange(count),0.,1.,0)
    return failed,{'intervalTests':tests,'maxDepth':deepest,'minCertifiedMarginMm':None if not np.isfinite(minimum) else minimum}

def audit_shared_motion(start,end,faces):
    assert np.isfinite(start).all() and np.isfinite(end).all()
    # Shared pairs always overlap their swept boxes, so build them directly
    # from vertex incidence instead of screening nonadjacent swept pairs again.
    incidence={}
    for i,face in enumerate(faces):
        for v in face:incidence.setdefault(int(v),[]).append(i)
    pairs=sorted({(a,b) for v,ids in incidence.items() for a,b in combinations(ids,2)})
    buckets={1:[],2:[]}
    for i,j in pairs:
        s=np.intersect1d(faces[i],faces[j]);assert len(s) in (1,2)
        buckets[len(s)].append((i,j,s,np.setdiff1d(faces[i],s),np.setdiff1d(faces[j],s)))
    results=[]
    for k,rows in buckets.items():
        failed=[];tests=0;depth=0;margin=np.inf
        for p in range(0,len(rows),2048):
            batch=rows[p:p+2048]
            bad,info=certify_shared(start,end,np.stack([v[2] for v in batch]),np.stack([v[3] for v in batch]),np.stack([v[4] for v in batch]))
            failed.extend({'pair':list(batch[i][:2]),**v} for i,v in bad.items())
            tests+=info['intervalTests'];depth=max(depth,info['maxDepth'])
            if info['minCertifiedMarginMm'] is not None:margin=min(margin,info['minCertifiedMarginMm'])
        results.append({'sharedVertexCount':k,'pairs':len(rows),'unresolvedCount':len(failed),'unresolved':failed,'intervalTests':tests,'maxDepth':depth,'minCertifiedMarginMm':None if not np.isfinite(margin) else margin})
    return {'groups':results,'allSharedPairsSeparatedBeyondSharedFeature':all(not r['unresolvedCount'] for r in results),'numericalMarginMm':EPS,'exactArithmeticCertified':False,'motion':'linear vertex interpolation only'}
