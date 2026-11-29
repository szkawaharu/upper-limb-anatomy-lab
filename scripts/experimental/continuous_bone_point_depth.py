"""Conservative continuous point-depth screen for a declared playback path.
Muscle samples interpolate linearly between material checkpoints; bone
translation is linear and rotation shortest-arc SLERP on each actual .375deg
frame interval. This is not full triangle/bone CCD or a certificate for the
browser's nonlinear pose solver. Floating-point distance and occupancy used.
"""
import numpy as np
from scipy.spatial.transform import Rotation

def screen_depth(a,b,qa,qb,pa,pb,scale,to_atlas,query,baseline,
                 tolerance=.1,max_depth=10,margin=1e-7):
    """a,b: sample world positions; p: bone pivot; q: xyzw quaternion.
    Signed distance positive inside, negative outside. Its 1-Lipschitz
    property bounds depth for the declared rigid local-coordinate trajectory.
    """
    a,b,pa,pb=map(lambda x:np.asarray(x,dtype=float),(a,b,pa,pb))
    baseline=np.asarray(baseline,dtype=float)
    assert a.shape==b.shape and a.shape==(len(baseline),3)
    assert np.isfinite(a).all() and np.isfinite(b).all()
    assert scale>0 and np.isfinite(scale) and np.isfinite(baseline).all()
    assert np.all(baseline>=0)
    ra,rb=Rotation.from_quat(qa),Rotation.from_quat(qb)
    rot=(ra.inv()*rb).as_rotvec()
    theta=np.linalg.norm(rot)
    va,vb=a-pa,b-pb
    speed=(np.linalg.norm(vb-va,axis=1)+theta*np.maximum(
        np.linalg.norm(va,axis=1),np.linalg.norm(vb,axis=1)))/scale
    assert np.isfinite(speed).all()
    # |d/dt (R(t)^-1 v(t))| <= |v'| + theta max(|va|,|vb|).
    checked=0;certified=0;unresolved=[];violations=[];max_upper=0.;max_observed=0.
    def walk(ids,lo,hi,depth):
        nonlocal checked,certified,max_upper,max_observed
        if not len(ids):return
        mid=(lo+hi)/2
        local=(ra*Rotation.from_rotvec(mid*rot)).inv().apply((1-mid)*va[ids]+mid*vb[ids])
        signed=np.asarray(query(to_atlas(local)),dtype=float)
        assert signed.shape==(len(ids),) and np.isfinite(signed).all()
        checked+=len(ids)
        observed=np.maximum(signed,0)-baseline[ids]
        max_observed=max(max_observed,float(observed.max()))
        upper=np.maximum(signed+speed[ids]*(hi-lo)/2+margin,0)-baseline[ids]
        good=upper<=tolerance
        certified+=int(good.sum())
        if good.any():max_upper=max(max_upper,float(upper[good].max()))
        bad=~good
        failed=bad&(observed>tolerance+margin)
        if failed.any():
            violations.extend((int(i),lo,hi,float(v)) for i,v in zip(ids[failed],observed[failed]))
        remaining=bad&~failed
        if not remaining.any():return
        if depth>=max_depth:
            unresolved.extend((int(i),lo,hi,float(v)) for i,v in zip(ids[remaining],upper[remaining]))
            return
        walk(ids[remaining],lo,mid,depth+1)
        walk(ids[remaining],mid,hi,depth+1)
    walk(np.arange(len(a)),0.,1.,0)
    return dict(samples=len(a),distanceQueries=checked,certifiedSubintervals=certified,
                unresolvedSubintervals=len(unresolved),violationSubintervals=len(violations),
                unresolvedSampleCount=len({x[0] for x in unresolved}),
                violationSampleCount=len({x[0] for x in violations}),
                unresolvedExamples=unresolved[:10],violationExamples=violations[:10],
                maxCertifiedUpperIncreaseMm=max_upper,maxObservedIncreaseMm=max_observed,
                allPointDepthIntervalsWithinGuard=not unresolved and not violations)

def synthetic():
    q=[0,0,0,1];p=np.zeros(3)
    # Signed distance of unit sphere: endpoints outside, midpoint inside.
    query=lambda x:1-np.linalg.norm(x,axis=1)
    args=(q,q,p,p,1.,lambda x:x,query,np.zeros(1))
    r=screen_depth(np.array([[-2.,0,0]]),np.array([[2.,0,0]]),*args)
    assert r['violationSampleCount']==1 and not r['allPointDepthIntervalsWithinGuard']
    r=screen_depth(np.array([[-2.,2,0]]),np.array([[2.,2,0]]),*args)
    assert r['allPointDepthIntervalsWithinGuard']
    # Existing penetration is allowed only up to the unchanged depth increase.
    r=screen_depth(np.array([[.5,0,0]]),np.array([[.5,0,0]]),
                   q,q,p,p,1.,lambda x:x,query,np.array([.5]))
    assert r['allPointDepthIntervalsWithinGuard']
    # Rotating local coordinates: a plane test crosses the depth threshold.
    rb=Rotation.from_rotvec([0,0,np.pi]).as_quat()
    r=screen_depth(np.array([[1.,0,0]]),np.array([[1.,0,0]]),
                   q,rb,p,p,1.,lambda x:x,lambda x:-x[:,1],np.zeros(1))
    assert r['violationSampleCount']==1
    # Uncertain bound at maximum recursion must never become a pass.
    r=screen_depth(np.array([[-2.,2,0]]),np.array([[2.,2,0]]),*args,max_depth=0)
    assert r['unresolvedSampleCount']==1 and not r['allPointDepthIntervalsWithinGuard']

if __name__=='__main__':
    synthetic()
    print('PASS continuous depth: hidden penetration, separated trajectory, baseline overlap, rotation, unresolved guard')
