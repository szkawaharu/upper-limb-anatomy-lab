"""Adaptive depth-increase screen over whole material triangles and time.
For a linearly interpolated triangle and rigid SLERP bone frame, bound
depth increase at every barycentric position. Uses floating-point mesh
distance queries; not exact-arithmetic CCD, not strict nonpenetration.
"""
import numpy as np
from scipy.spatial.transform import Rotation

def subdivide(x):
    a,b,c=x[:,0],x[:,1],x[:,2]
    ab=(a+b)/2;bc=(b+c)/2;ca=(c+a)/2
    return np.stack([np.stack([a,ab,ca],1),np.stack([ab,b,bc],1),
                     np.stack([ca,bc,c],1),np.stack([ab,bc,ca],1)],1).reshape(-1,3,3)

def relative_motion_bounds(ra,rot,u,v,lo,hi,scale):
    """Taylor bound in the moving bone chart, retaining velocity cancellation.
    R(t)=Ra exp(t [rot]x), local=R(t)^T ((1-t)u+t v).
    ||local''|| <= theta^2 max(||u||,||v||)+2 theta ||v-u||.
    The midpoint Taylor remainder bounds every time and convex material point.
    to_atlas must be a rigid coordinate map divided by scale (as before).
    """
    theta=np.linalg.norm(rot);mid=(lo+hi)*.5;dt=(hi-lo)*.5
    R=ra*Rotation.from_rotvec(mid*rot)
    def apply(z):return R.inv().apply(z.reshape(-1,3)).reshape(z.shape)
    local=apply((1-mid)*u+mid*v)
    delta=v-u
    speed=(np.linalg.norm(delta,axis=-1)+theta*np.maximum(np.linalg.norm(u,axis=-1),np.linalg.norm(v,axis=-1)))/scale
    accel=(theta**2*np.maximum(np.linalg.norm(u,axis=-1),np.linalg.norm(v,axis=-1))+2*theta*np.linalg.norm(delta,axis=-1))/scale
    deriv=apply(delta)-np.cross(rot,local)
    taylor=np.linalg.norm(deriv,axis=-1)/scale*dt+.5*accel*dt**2
    return local,np.minimum(speed*dt,taylor)

def screen_triangle_depth(rest,a,b,qa,qb,pa,pb,scale,to_atlas,signed_query,
                          tolerance=.1,margin=1e-7,max_depth=12,max_cells=2000000,relative_bound=False):
    rest,a,b,pa,pb=map(lambda x:np.asarray(x,dtype=float),(rest,a,b,pa,pb))
    assert rest.shape==a.shape==b.shape and rest.ndim==3 and rest.shape[1:]==(3,3)
    assert all(np.isfinite(x).all() for x in (rest,a,b,pa,pb))
    assert np.isfinite(scale) and scale>0 and max_cells>0
    ra,rb=Rotation.from_quat(qa),Rotation.from_quat(qb)
    rot=(ra.inv()*rb).as_rotvec();theta=np.linalg.norm(rot)
    # The local coordinate of every barycentric point is affine in the
    # triangle vertices at a fixed time. Each vertex speed upper bound
    # also bounds the speed of every convex combination of the vertices.
    va,vb=a-pa,b-pb
    visited=0;passed=0;violations=0;unresolved=0;max_upper=0.;max_observed=0.
    bad_ids=set();uncertain_ids=set();budget_skipped=0;depth_skipped=0
    def walk(ids,r,u,v,lo,hi,depth):
        nonlocal visited,passed,violations,unresolved,max_upper,max_observed,budget_skipped,depth_skipped
        if not len(ids):return
        if visited+len(ids)>max_cells:
            budget_skipped+=len(ids);unresolved+=len(ids);uncertain_ids.update(map(int,ids));return
        visited+=len(ids)
        mid=(lo+hi)/2;dt=(hi-lo)/2
        if relative_bound:
            local,temporal=relative_motion_bounds(ra,rot,u,v,lo,hi,scale)
        else:
            local=(ra*Rotation.from_rotvec(mid*rot)).inv().apply(
                ((1-mid)*u+mid*v).reshape(-1,3)).reshape(-1,3,3)
            speed=(np.linalg.norm(v-u,axis=2)+theta*np.maximum(
                np.linalg.norm(u,axis=2),np.linalg.norm(v,axis=2)))/scale
            temporal=speed*dt
        cur=to_atlas(local.reshape(-1,3)).reshape(-1,3,3)
        # Bound 1: positive penetration depth is 1-Lipschitz. The
        # displacement of any point from its rest location is bounded
        # by the maximum of the three vertex displacement bounds.
        move=np.max(np.linalg.norm(cur-r,axis=2)+temporal,axis=1)+margin
        assert np.isfinite(move).all()
        good=move<=tolerance
        passed+=int(good.sum())
        if good.any():max_upper=max(max_upper,float(move[good].max()))
        remaining=~good
        if not remaining.any():return
        ids,r,u,v,cur,temporal,move=[x[remaining] for x in (ids,r,u,v,cur,temporal,move)]
        rc,cc=r.mean(axis=1),cur.mean(axis=1)
        rr=np.linalg.norm(r-rc[:,None,:],axis=2).max(axis=1)
        cr=np.linalg.norm(cur-cc[:,None,:],axis=2).max(axis=1)
        tr=temporal.max(axis=1)
        ds=np.asarray(signed_query(cc),float)
        rs=np.asarray(signed_query(rc),float)
        assert ds.shape==rs.shape==(len(ids),) and np.isfinite(ds).all() and np.isfinite(rs).all()
        # Bound 2: current signed distance upper bound minus rest depth
        # lower bound. The AABB-exterior query may overestimate negative
        # signed distance, but still returns exact zero penetration depth.
        lower=np.maximum(np.maximum(rs,0)-rr-margin,0)
        upper=np.maximum(ds+cr+tr+margin,0)-lower
        bound=np.minimum(move,upper)
        observed=np.maximum(ds,0)-np.maximum(rs,0)
        max_observed=max(max_observed,float(observed.max()))
        good=bound<=tolerance
        passed+=int(good.sum())
        if good.any():max_upper=max(max_upper,float(bound[good].max()))
        failed=(~good)&(observed>tolerance+margin)
        violations+=int(failed.sum());bad_ids.update(map(int,ids[failed]))
        more=~(good|failed)
        if not more.any():return
        if depth>=max_depth:
            depth_skipped+=int(more.sum());unresolved+=int(more.sum());uncertain_ids.update(map(int,ids[more]));return
        # Bisect time when temporal uncertainty dominates. Otherwise split
        # the barycentric triangle into four children, keeping material IDs.
        time=more&(tr>np.maximum(rr,cr))
        space=more&~time
        if time.any():
            for l,h in [(lo,mid),(mid,hi)]:
                walk(ids[time],r[time],u[time],v[time],l,h,depth+1)
        if space.any():
            walk(np.repeat(ids[space],4),subdivide(r[space]),subdivide(u[space]),
                 subdivide(v[space]),lo,hi,depth+1)
    walk(np.arange(len(rest)),rest,va,vb,0.,1.,0)
    return {'triangles':len(rest),'visitedCells':visited,'certifiedCells':passed,
            'violationCells':violations,'unresolvedCells':unresolved,
            'violationTriangles':len(bad_ids),'unresolvedTriangles':len(uncertain_ids),
            'budgetSkippedCells':budget_skipped,'depthLimitCells':depth_skipped,'relativeTaylorBound':relative_bound,
            'maxCells':max_cells,'maxDepth':max_depth,
            'violationExamples':sorted(bad_ids)[:20],'unresolvedExamples':sorted(uncertain_ids)[:20],
            'maxObservedIncreaseMm':max_observed,'maxCertifiedUpperIncreaseMm':max_upper,
            'allTriangleDepthIntervalsWithinGuard':not violations and not unresolved,
            'guardMm':tolerance,'exactArithmeticCertified':False,
            'strictNoNewInsideCertified':False,'productAccepted':False}

def synthetic():
    q=[0,0,0,1];p=np.zeros(3);sphere=lambda x:1-np.linalg.norm(x,axis=1)
    tri=np.array([[[-2.,-.1,0],[-2.,.1,0],[-2.,0,.1]]])
    args=(q,q,p,p,1.,lambda x:x,sphere)
    r=screen_triangle_depth(tri,tri,tri+[4,0,0],*args)
    assert r['violationTriangles']==1
    r=screen_triangle_depth(tri,tri,tri+[0,0,2],*args)
    assert r['allTriangleDepthIntervalsWithinGuard']
    inside=np.array([[[.4,0,0],[.5,0,.1],[.5,.1,0]]])
    r=screen_triangle_depth(inside,inside,inside,*args)
    assert r['allTriangleDepthIntervalsWithinGuard']
    # A finite work budget cannot produce a false pass.
    r=screen_triangle_depth(tri,tri,tri+[0,0,2],*args,max_cells=0+1,max_depth=0)
    # Depending on the bound this case can be proven at root; use a
    # near-tangent path whose root cannot be certified.
    t=np.array([[[-2.,1.02,0],[-2.,1.02,.01],[-2.,1.03,0]]])
    r=screen_triangle_depth(t,t,t+[4,0,0],*args,max_depth=0)
    assert r['unresolvedTriangles']==1 and not r['allTriangleDepthIntervalsWithinGuard']
    # Independently sample noncommuting initial rotations and arbitrary linear
    # world paths to verify the Taylor bound, including pure co-rotation.
    rng=np.random.default_rng(77)
    for _ in range(24):
        ra=Rotation.random(random_state=rng);rot=rng.normal(size=3);rot*=rng.uniform(0,3)/np.linalg.norm(rot)
        u=rng.normal(size=(17,3,3));v=rng.normal(size=u.shape)
        lo,hi=sorted(rng.uniform(0,1,2))
        mid,bound=relative_motion_bounds(ra,rot,u,v,lo,hi,1.)
        for sample_time in np.linspace(lo,hi,31):
            exact=(ra*Rotation.from_rotvec(sample_time*rot)).inv().apply(((1-sample_time)*u+sample_time*v).reshape(-1,3)).reshape(u.shape)
            assert np.all(np.linalg.norm(exact-mid,axis=-1)<=bound+1e-12)
    ra=Rotation.identity();rot=np.array([0.,0.,.01]);u=np.array([[[100.,0,0],[100.,.1,0],[100.,0,.1]]])
    v=Rotation.from_rotvec(rot).apply(u.reshape(-1,3)).reshape(u.shape)
    _,bound=relative_motion_bounds(ra,rot,u,v,0.,1.,1.)
    assert bound.max()<.01
    assert screen_triangle_depth(tri,tri,tri+[4,0,0],*args,relative_bound=True)['violationTriangles']==1
    assert not screen_triangle_depth(t,t,t+[4,0,0],*args,max_depth=0,relative_bound=True)['allTriangleDepthIntervalsWithinGuard']
    print('PASS whole triangle depth: hidden penetration, separated path, unchanged overlap, unresolved guard, relative-motion Taylor bound',flush=True)

if __name__=='__main__':synthetic()
