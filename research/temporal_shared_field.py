"""Research utilities for a shared smooth spatial correction on native knots.

The functions below enforce representation and compute linearized volume
rows. They do not certify continuous contact, material volume or anatomy.
"""
from __future__ import annotations
import numpy as np

def raised_cosine_weights(steps,center,halfwidth):
    """Zero at and beyond endpoints; unit center, zero endpoint derivative."""
    steps=np.asarray(steps,float)
    if halfwidth<=0 or not np.isfinite(steps).all():raise ValueError('invalid support')
    a=np.abs((steps-center)/halfwidth)
    return np.where(a>=1.,0.,.5+.5*np.cos(np.pi*a))

def shared_series(parent,field,weights,movable,scale=None):
    """Apply the exact sampled scalar field; unmodified vertices and zero
    endpoints are copied, not rerounded. Parent array must be native knots."""
    p=np.asarray(parent,float);d=np.asarray(field,float);w=np.asarray(weights,float);k=np.asarray(movable,bool)
    if p.ndim!=3 or p.shape[1:]!=d.shape or d.ndim!=2 or d.shape[1]!=3 or w.shape!=(len(p),) or k.shape!=(len(d),):
        raise ValueError('shape mismatch')
    if not all(np.isfinite(x).all()for x in (p,d,w)) or np.any(d[~k]!=0):
        raise ValueError('nonfinite or immovable correction')
    q=p.copy();ix=np.flatnonzero(k&np.any(d!=0,axis=1))
    js=np.flatnonzero(w!=0)
    if len(ix) and len(js):
        z=p[np.ix_(js,ix)]+w[js,None,None]*d[ix][None]
        if scale is not None:
            if not np.isfinite(scale) or scale<=0:raise ValueError('invalid scale')
            z=(z*scale).astype('f4').astype(float)/scale
        q[np.ix_(js,ix)]=z
    return q

def normalized_volume_gradient(vertices,faces,ref_volume,center=None):
    """Signed triangle-shell volume ratio and gradient; for closed oriented
    surface only. Caller must independently verify topology and geometry."""
    v=np.asarray(vertices,float);f=np.asarray(faces,int)
    if v.ndim!=2 or v.shape[1]!=3 or f.ndim!=2 or f.shape[1]!=3 or np.any(f<0)or np.any(f>=len(v)) or not np.isfinite(ref_volume) or ref_volume<=0:
        raise ValueError('invalid closed shell parameters')
    c=v.mean(0) if center is None else np.asarray(center,float)
    a,b,d=(v[f[:,i]]-c for i in range(3))
    v6=np.einsum('ij,ij->i',a,np.cross(b,d)).sum()
    grad=np.zeros_like(v)
    for i,g in enumerate((np.cross(b,d),np.cross(d,a),np.cross(a,b))):np.add.at(grad,f[:,i],g)
    return float(v6/(6*ref_volume)),grad/(6*ref_volume)

def volume_interval_rows(ratio,gradient,weight,low,high):
    """Linear inequalities on one shared displacement increment: A*d <= b.
    Does not replace a nonlinear or continuous volume check."""
    if not low<=ratio<=high or not np.isfinite(gradient).all() or not np.isfinite(weight):raise ValueError('invalid volume interval or starting ratio')
    g=weight*np.asarray(gradient,float).reshape(-1)
    return np.stack((g,-g)),np.array([high-ratio,ratio-low])
