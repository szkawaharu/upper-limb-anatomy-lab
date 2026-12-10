"""Disjoint sets of writable vertices based on all affected tetrahedra."""
from types import SimpleNamespace
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sparse_volume_scoped import repair_volume_lp

def repair_blocks(solid, seed, trust=.035, frontier=False):
    jstat=lambda x:np.linalg.det(solid.edges(x.astype('f4').astype(float))@solid.inverse)
    j=jstat(seed)
    bad=np.flatnonzero((j<.95)|(j>1.05))
    info=dict(frontier=frontier,initialBad=len(bad),components=[],accepted=False)
    if j.min()<=0 or not len(bad):
        info['accepted']=not len(bad) and j.min()>0
        info['remaining']=bad.tolist()
        return seed.copy(),info
    t=solid.tets
    incident=np.unique(t[bad])
    if frontier:
        incident=np.union1d(incident,np.unique(t[np.isin(t,incident).sum(1)>=2]))
    vertices=np.intersect1d(incident,solid.free)
    adj=np.argwhere(np.isin(t,vertices))
    rows=np.searchsorted(vertices,t[adj[:,0],adj[:,1]])
    H=coo_matrix((np.ones(len(adj)),(rows,adj[:,0])),shape=(len(vertices),len(t))).tocsr()
    nc,labels=connected_components(H@H.T)
    reg=np.full(len(t),-1,dtype=int)
    np.maximum.at(reg,adj[:,0],labels[rows])
    assert np.array_equal(reg[adj[:,0]],labels[rows])
    if not (reg[bad]>=0).all():
        info['remaining']=bad.tolist()
        info['reason']='no-writable-incident-vertex'
        return seed.copy(),info
    z=seed.copy()
    for k in range(nc):
        ids=vertices[labels==k]; cells=np.flatnonzero(reg==k)
        if not np.isin(cells,bad).any():continue
        restricted=SimpleNamespace(rest=solid.rest,tets=t,fixed=solid.fixed,
                                   free=ids,inverse=solid.inverse,edges=solid.edges)
        y,report=repair_volume_lp(restricted,seed,trust=trust,
                                  direct=not frontier,retain_partial=True,cells=cells)
        z[ids]=y[ids]
        info['components'].append(dict(vertices=len(ids),cells=len(cells),**report))
    mm=float(np.linalg.norm(z-seed,axis=1).max())
    assert mm<=trust and np.array_equal(z[solid.fixed],seed[solid.fixed])
    info.update(maxDisplacementMm=mm)
    q=jstat(z)
    remain=np.flatnonzero((q<.95)|(q>1.05))
    info.update(accepted=not len(remain),remaining=remain.tolist())
    return z,info
