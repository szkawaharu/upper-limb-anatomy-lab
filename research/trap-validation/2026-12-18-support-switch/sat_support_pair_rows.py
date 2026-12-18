"""All support-pair separating-axis linearization for solver proposals.

For two triangles the gap on a chosen, dynamically recomputed oriented axis
is the minimum of the nine pair distances. A single currently active pair
is not differentiable at a tie and its derivative can miss a support switch.
Providing every row to a linearized solver prevents that specific omission.
These are proposal rows, not a swept separation certificate. Independent
continuous exact contact, surface and volume gates are still required.
"""
from __future__ import annotations
import numpy as np

def support_pair_rows(points: np.ndarray, axis: int, sign: int = 1):
    """Return (gap, flattened position gradient) for each support pair.

    Axis -1: oriented wedge normal through points 0,1,2 against point 3.
    Axes 0/1: normal of first/second triangle; 2..10: edge-cross axes.
    Positive gap denotes separation on the specified oriented axis.
    """
    p=np.asarray(points,dtype=float)
    if axis==-1:
        if p.shape!=(4,3): raise ValueError("wedge requires four points")
        ui,uj,vi,vj=0,1,0,2;pairs=[(0,3)]
    elif 0<=axis<=10:
        if p.shape!=(6,3): raise ValueError("triangle pair requires six points")
        if axis==0:ui,uj,vi,vj=0,1,1,2
        elif axis==1:ui,uj,vi,vj=3,4,4,5
        else:
            i,j=divmod(axis-2,3);ui,uj,vi,vj=i,(i+1)%3,3+j,3+(j+1)%3
        pairs=[(a,b) for a in range(3) for b in range(3,6)]
    else:raise ValueError("invalid axis")
    if sign not in (-1,1):raise ValueError("orientation must be +/-1")
    u,w=p[uj]-p[ui],p[vj]-p[vi];r=np.cross(u,w);length=np.linalg.norm(r)
    if not np.isfinite(length) or length<1e-20:raise ValueError("degenerate separating axis")
    h=r/length;n=sign*h;out=[]
    for a,b in pairs:
        d=p[b]-p[a];t=sign*(d-h*(d@h))/length
        du,dv=np.cross(w,t),np.cross(t,u)
        g=np.zeros_like(p);g[b]+=n;g[a]-=n
        g[uj]+=du;g[ui]-=du;g[vj]+=dv;g[vi]-=dv
        out.append((float(d@n),g.ravel()))
    return out

def gap(points,axis,sign=1):
    return min(v for v,_ in support_pair_rows(points,axis,sign))

def self_test():
    rng=np.random.default_rng(1512);errors=[]
    for axis in range(-1,11):
        for _ in range(30):
            p=rng.normal(size=(4 if axis==-1 else 6,3))
            d=rng.normal(size=p.shape);d/=np.linalg.norm(d);sign=int(rng.choice([-1,1]))
            eps=1e-6;rows=support_pair_rows(p,axis,sign)
            plus=support_pair_rows(p+eps*d,axis,sign)
            minus=support_pair_rows(p-eps*d,axis,sign)
            for (_,g),(vp,_),(vm,_) in zip(rows,plus,minus):
                numeric=(vp-vm)/(2*eps);analytic=float(g@d.ravel())
                errors.append(abs(numeric-analytic)/max(1,abs(numeric),abs(analytic)))
    assert max(errors)<1e-6,max(errors)
    # All B vertices have equal initial support. The first active pair does not
    # move, but another B vertex approaches A: active-only falsely predicts no change.
    p=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,.01],[1,0,.01],[0,1,.01]],float)
    d=np.zeros_like(p);d[4,2]=-.001
    rows=support_pair_rows(p,0,1)
    old_active=min(rows,key=lambda a:a[0]);old_pred=old_active[0]+old_active[1]@d.ravel()
    all_pred=min(v+g@d.ravel() for v,g in rows)
    actual=gap(p+d,0,1)
    assert abs(old_pred-.01)<1e-12
    assert abs(all_pred-.009)<1e-12 and abs(actual-all_pred)<1e-12
    print(f"PASS: {len(errors)} support-row directional derivatives; max scaled error {max(errors):.3g}; explicit support-switch regression.")
if __name__=="__main__":self_test()
