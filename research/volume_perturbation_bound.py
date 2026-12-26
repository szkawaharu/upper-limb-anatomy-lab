"""Conservative signed-volume perturbation bound for a linear triangle chart.

Aggregate the first-order volume derivative at each vertex before taking
absolute values. This retains exact cancellation between incident faces.
Bernstein coefficients enclose the quadratic gradient along the entire
linear pose interval. The second- and third-order terms use triangle-wise
norm inequalities. Bounds any time-dependent per-vertex Euclidean error
within supplied radii, without assuming their directions or independence.

A signed-volume bound is not a material/local volume, contact or shape
certificate; floating-point radii must be established separately.
"""
from __future__ import annotations
import numpy as np

def _norm(v):
    return np.linalg.norm(v, axis=-1)

def coefficients(a, b, faces):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float);f=np.asarray(faces)
    if a.ndim!=2 or a.shape[1]!=3 or a.shape!=b.shape or f.ndim!=2 or f.shape[1]!=3 or f.dtype.kind not in "iu" or np.any(f<0) or np.any(f>=len(a)) or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("invalid triangle chart")
    za=a[f];zb=b[f]
    grad=np.zeros((3,len(a),3))
    for k in range(3):
        j,l=(k+1)%3,(k+2)%3
        g0=np.cross(za[:,j],za[:,l])
        g1=.5*(np.cross(za[:,j],zb[:,l])+np.cross(zb[:,j],za[:,l]))
        g2=np.cross(zb[:,j],zb[:,l])
        ids=f[:,k]
        for h,g in enumerate((g0,g1,g2)):
            for q in range(3):
                grad[h,:,q]+=np.bincount(ids,weights=g[:,q],minlength=len(a))
    # For any t in [0,1], degree-2 Bernstein weights are nonnegative and
    # sum to one; gradient vector is within their convex hull.
    gmax=_norm(grad).max(axis=0)/6
    face_norm=np.maximum(_norm(za),_norm(zb))
    return gmax,face_norm

def bound(radii,faces,gmax,face_norm):
    e=np.asarray(radii,dtype=float);f=np.asarray(faces)
    if e.shape!=gmax.shape or not np.isfinite(e).all() or np.any(e<0):
        raise ValueError("invalid error radii")
    a,b,c=e[f].T;x,y,z=face_norm.T
    first=float(np.dot(e,gmax))
    remainder=float((a*b*z+a*c*y+b*c*x+a*b*c).sum()/6)
    return first+remainder

def signed_volume(v,faces):
    p=v[faces]
    return float(np.einsum('ij,ij->i',p[:,0],np.cross(p[:,1],p[:,2])).sum()/6)
