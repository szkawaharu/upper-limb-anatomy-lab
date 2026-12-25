"""Research target generator; not shape, contact, or anatomical validation.

Local proper rotations with soft reference positions, optional near-seam
difference preservation, and independent signed-volume constraints for each
closed part. Exact immovable vertices are preserved. All final geometry and
continuous motion require independent checks.
"""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import factorized

@dataclass(frozen=True)
class Result:
    vertices: np.ndarray
    volume_ref: np.ndarray
    volume_final: np.ndarray
    max_step: float
    volume_history: tuple

def volume_and_gradient(vertices, parts, centers):
    """Analytic signed-volume gradient for closed oriented triangle parts."""
    v = np.asarray(vertices, dtype=float)
    vals, grads = [], []
    for f, center in zip(parts, centers):
        a, b, c = (v[f[:, j]] - center for j in range(3))
        vals.append(np.einsum("ij,ij->i", a, np.cross(b,c)).sum()/6.)
        g = np.zeros_like(v)
        for j, h in enumerate((np.cross(b,c),np.cross(c,a),np.cross(a,b))):
            np.add.at(g, f[:,j], h/6.)
        grads.append(g)
    return np.array(vals), np.stack(grads)

def oriented_closed(faces):
    """Topological orientation test only; not geometric validity."""
    f = np.asarray(faces, dtype=np.int64)
    if f.ndim!=2 or f.shape[1]!=3 or len(f)==0:return False
    e = f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2)
    _, inv, count = np.unique(np.sort(e,axis=1),axis=0,return_inverse=True,return_counts=True)
    direction=np.bincount(inv,weights=np.where(e[:,0]<e[:,1],1.,-1.))
    return bool(np.all(count==2) and np.all(direction==0))

def generate_target(rest, initial, parts, movable, target, tether,
                    seams=None, iterations=35, edge_floor=.5):
    """Generate a proposed deformation from consistent-coordinate arrays.

    Parts are disjoint oriented closed face arrays. Seams are optional
    (i,j,weight) soft cross-part links preserving initial vector differences,
    not welded surfaces. Tether is positive per vertex. A singular volume
    system is a failed proposal, not permission to relax a constraint.
    """
    x=np.asarray(rest,float);v0=np.asarray(initial,float);dest=np.asarray(target,float)
    active=np.asarray(movable,bool);ww=np.asarray(tether,float)
    parts=tuple(np.asarray(f,np.int64)for f in parts)
    if (x.ndim!=2 or x.shape[1]!=3 or v0.shape!=x.shape or dest.shape!=x.shape or
        active.shape!=(len(x),) or ww.shape!=(len(x),) or
        not all(np.isfinite(y).all()for y in (x,v0,dest,ww)) or np.any(ww<=0)
        or not np.any(active) or not parts or iterations<1 or edge_floor<=0):
        raise ValueError("invalid inputs")
    allf=np.concatenate(parts)
    if np.any(allf<0)or np.any(allf>=len(x)):raise ValueError("face index out of bounds")
    owners=np.full(len(x),-1,int);centers=[]
    for i,f in enumerate(parts):
        if not oriented_closed(f):raise ValueError("closed oriented topology required")
        vs=np.unique(f)
        if np.any(owners[vs]!=-1):raise ValueError("parts must be disjoint")
        owners[vs]=i;centers.append(x[vs].mean(0))
    if np.any(owners<0):raise ValueError("unowned vertex")
    e=np.unique(np.sort(allf[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
    a,b=e.T;u=x[a]-x[b];w=1./np.maximum(np.linalg.norm(u,axis=1),edge_floor)**2
    if seams is None:
        sa=sb=np.empty(0,dtype=np.int64);sw=np.empty(0)
    else:
        z=np.asarray(seams,float)
        if z.ndim!=2 or z.shape[1]!=3 or not np.isfinite(z).all():raise ValueError("invalid seams")
        sa,sb=z[:,:2].astype(np.int64).T;sw=z[:,2]
        if (not np.array_equal(z[:,:2],z[:,:2].astype(np.int64)) or np.any(sa<0) or
            np.any(sb<0) or np.any(sa>=len(x)) or np.any(sb>=len(x)) or
            np.any(sw<=0) or np.any(owners[sa]==owners[sb])):
            raise ValueError("invalid cross-part seam")
    sd=v0[sa]-v0[sb]
    g=coo_matrix((np.r_[w,w,sw,sw],(np.r_[a,b,sa,sb],np.r_[b,a,sb,sa])),
                 shape=(len(x),len(x))).tocsr()
    mat=(diags(np.asarray(g.sum(1)).ravel())-g+diags(ww)).tocsr()
    ids=np.flatnonzero(active);fixed=~active
    solve=factorized(mat[ids][:,ids].tocsc())
    rhs0=ww[:,None]*dest-mat[:,fixed]@v0[fixed]
    ref,_=volume_and_gradient(v0,parts,centers)
    if np.any(ref<=0):raise ValueError("positive signed volume required")
    changing=np.array([np.any(active[np.unique(f)])for f in parts])
    v=v0.copy();history=[];max_step=0.
    for _ in range(iterations):
        d=v[a]-v[b];S=np.zeros((len(x),3,3))
        outer=w[:,None,None]*d[:,:,None]*u[:,None,:]
        np.add.at(S,a,outer);np.add.at(S,b,outer)
        U,_,Vt=np.linalg.svd(S);neg=np.linalg.det(U@Vt)<0;U[neg,:,-1]*=-1;rot=U@Vt
        local=np.einsum('nij,nj->ni',.5*(rot[a]+rot[b]),u)
        rhs=rhs0.copy()
        np.add.at(rhs,a,w[:,None]*local);np.add.at(rhs,b,-w[:,None]*local)
        np.add.at(rhs,sa,sw[:,None]*sd);np.add.at(rhs,sb,-sw[:,None]*sd)
        proposed=solve(rhs[ids]);values,grad=volume_and_gradient(v,parts,centers)
        grad=grad[changing][:,ids,:];solved=np.stack([solve(row)for row in grad])
        schur=np.einsum('nik,mik->nm',grad,solved)
        target_v=(ref-values)[changing]-np.einsum('nik,ik->n',grad,proposed-v[ids])
        multipliers=np.linalg.solve(schur,target_v)
        proposed+=np.einsum('n,nik->ik',multipliers,solved)
        max_step=max(max_step,float(np.linalg.norm(proposed-v[ids],axis=1).max()))
        v[ids]=proposed;v[fixed]=v0[fixed]
        values,_=volume_and_gradient(v,parts,centers)
        if not np.isfinite(v).all() or not np.isfinite(values).all():raise ValueError("nonfinite iterate")
        history.append(tuple(values.tolist()))
    if not np.array_equal(v[fixed],v0[fixed]):raise AssertionError("fixed vertices moved")
    return Result(v,ref,np.array(history[-1]),max_step,tuple(history))
