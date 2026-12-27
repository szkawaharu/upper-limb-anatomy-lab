"""Research utility: fixed-owner-aware static triangle separation rows.

A selected axis is an actual unit direction, not an inferred anatomical
attachment or a guarantee of feasible simultaneous mesh separation.
For a given direction, all nine barycentric endpoint inequalities must hold;
the minimum strictly positive gap verifies separation along that direction.
Only immutable, already qualified geometry should supply the input.
"""
from __future__ import annotations
import numpy as np

def projection_gap(a,b,n):
    a,b,n=np.asarray(a,float),np.asarray(b,float),np.asarray(n,float)
    return float(np.min(b@n)-np.max(a@n))

def candidate_axes(a,b,eps=1e-12):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=(3,3) or b.shape!=(3,3) or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("finite 3x3 triangles required")
    ea=np.roll(a,-1,axis=0)-a;eb=np.roll(b,-1,axis=0)-b
    na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1])
    if np.linalg.norm(na)<=eps or np.linalg.norm(nb)<=eps:
        raise ValueError("degenerate triangles are not silently certified")
    raw=[na,nb]+[np.cross(x,y) for x in ea for y in eb]
    # In-plane axes help coplanar triangles; any verified projection gap
    # along any direction is independently a separating-plane certificate.
    raw += [np.cross(na,e) for e in ea]+[np.cross(nb,e) for e in eb]
    ans=[]
    for x in raw:
        norm=np.linalg.norm(x)
        if norm<=eps:continue
        n=x/norm
        if not any(abs(float(n@q))>1-1e-10 for q in ans):ans.append(n)
    return [v for n in ans for v in (n,-n)]

def pair_rows(a,b,n,margin):
    a,b,n=np.asarray(a,float),np.asarray(b,float),np.asarray(n,float)
    if margin<=0 or abs(np.linalg.norm(n)-1)>1e-8:raise ValueError("unit axis and positive margin required")
    # Variables are [da0,da1,da2,db0,db1,db2], 3 coordinates each.
    A=np.zeros((9,18));rhs=np.empty(9)
    for i in range(3):
        for j in range(3):
            k=3*i+j;A[k,3*i:3*i+3]=n;A[k,9+3*j:9+3*j+3]=-n
            rhs[k]=float((b[j]-a[i])@n-margin)
    return A,rhs

def choose_axis(a,b,fixed_a,fixed_b,trust,margin=0.001):
    if not np.isfinite(trust) or trust<=0:raise ValueError("positive finite coordinate trust bound required")
    fixed=np.r_[np.asarray(fixed_a,bool),np.asarray(fixed_b,bool)]
    if fixed.shape!=(6,):raise ValueError("three owner flags per triangle required")
    free=np.repeat(~fixed,3)
    axes=candidate_axes(a,b);rows=[]
    for n in axes:
        A,rhs=pair_rows(a,b,n,margin)
        # An individual row whose best possible free displacement cannot
        # achieve margin cannot be solved by this axis within the bound.
        # This is necessary, not sufficient for simultaneous groups.
        support=trust*np.abs(A[:,free]).sum(axis=1)
        violation=np.maximum(-(rhs+support),0)
        if violation.max(initial=0)>1e-10:continue
        required=np.maximum(-rhs,0)
        ratio=np.divide(required,support,out=np.zeros_like(required),where=support>1e-15)
        rows.append((float(ratio.max()),float(required.sum()),float(required.max()),n,A,rhs))
    if not rows:return None
    rows.sort(key=lambda x:(x[0],x[1],x[2],tuple(x[3])))
    r=rows[0]
    return dict(axis=r[3],matrix=r[4],rhs=r[5],max_row_fraction=r[0],needed_sum_mm=r[1],required_mm=r[2],initial_gap_mm=projection_gap(a,b,r[3]))

def validate_axis(a,b,n,margin=0.001,tolerance=1e-10):
    gap=projection_gap(a,b,n)
    return bool(gap>=margin-tolerance),gap
