"""Topology-only, non-release comparison on an unchanged skin/attachment mesh.

TetGen surface preservation: https://www.wias-berlin.de/software/tetgen/1.5/doc/manual/manual005.html
Python API: https://tetgen.pyvista.org/api.html
"""
from pathlib import Path
import json, numpy as np
import tetgen
from scipy.spatial import cKDTree

r=Path('test-results')
c=np.load(r/'pilot/reference/cage.npz',allow_pickle=False)
s=np.load(r/'pilot/reference/conforming.npz',allow_pickle=False)
base=c['nodes'];f=c['sourceFaces'].astype('i4')
n=len(c['sourcePoints'])
assert n==23187 and np.array_equal(base[:n],s['points'])
v=base[:n].copy()
pinned=np.flatnonzero(c['classes']>=0)
assert pinned.max()<n
out=r/'discretization';out.mkdir(exist_ok=True)
shell=np.unique(np.sort(f,axis=1),axis=0)
assert len(shell)==len(f)
tri=v[f]
pivot=v.mean(0)
shell_volume=abs(float(np.sum(np.einsum('ij,ij->i',tri[:,0]-pivot,np.cross(tri[:,1]-pivot,tri[:,2]-pivot)))/6))
assert shell_volume>0
def profile(V,T):
    t=V[T]
    E=(t[:,1:]-t[:,:1]).transpose(0,2,1)
    S=np.linalg.svd(E,compute_uv=False)
    assert np.all(S[:,-1]>0)
    J=np.linalg.det(E)
    F=np.unique(np.sort(np.concatenate([T[:,idx] for idx in ([0,1,2],[0,1,3],[0,2,3],[1,2,3])]),axis=1),axis=0,return_counts=True)
    skin=F[0][F[1]==1]
    cond=S[:,0]/S[:,-1]
    Vn=float(np.sum(np.abs(J))/6)
    return dict(vertices=len(V),cells=len(T),strictInteriorNodes=int(len(np.unique(T[T>=n]))),
                interiorOnlyCells=int((T>=n).all(axis=1).sum()),boundaryCells=int((T<n).any(axis=1).sum()),
                nonmanifoldFaceCount=int((F[1]>2).sum()),zeroVolume=int((J==0).sum()),
                shellIdentical=bool(np.array_equal(skin,shell)),volume=Vn,
                volumeRelError=abs(Vn-shell_volume)/shell_volume,
                cond=np.quantile(cond,[.5,.9,.95,.99,1]).tolist())
ref=profile(base,c['tets'])
results=dict(original=ref,candidate=None,releaseEligible=False,scope='stationary topology only')
print('REST_GRID_REFERENCE '+json.dumps(ref),flush=True)
def save():
    (out/'audit.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
save()
tg=tetgen.TetGen(v,f)
V,T,*_=tg.tetrahedralize(plc=True,quality=True,nobisect=True,minratio=1.8,
                        steinerleft=18000,nomergefacet=True,nomergevertex=True,docheck=True,quiet=True)
V=np.asarray(V,dtype='f8'); T=np.asarray(T,dtype='i4')
D,K=cKDTree(V).query(v)
assert np.isfinite(V).all() and np.all(D==0) and len(np.unique(K))==n, (float(D.max()),len(np.unique(K)))
order=np.r_[K,np.setdiff1d(np.arange(len(V)),K,assume_unique=True)]
mapping=np.empty(len(V),dtype='i4');mapping[order]=np.arange(len(V),dtype='i4')
V=V[order];T=mapping[T]
assert np.array_equal(V[:n],v) and np.array_equal(V[pinned],base[pinned])
assert len(np.unique(T))==len(V)
candidate=profile(V,T)
results['candidate']=candidate;save()
print('REST_GRID_CANDIDATE '+json.dumps(candidate),flush=True)
assert candidate['shellIdentical'] and not candidate['nonmanifoldFaceCount']
assert not candidate['zeroVolume'] and candidate['volumeRelError']<=1e-7
# Signed orientation is repaired by a vertex swap; this preserves the cells.
E=(V[T][:,1:]-V[T][:,:1]).transpose(0,2,1)
neg=np.linalg.det(E)<0
T[neg]=T[neg][:,[0,2,1,3]]
np.savez_compressed(out/'rest-alternative.npz',nodes=V,tets=T,faces=f,pinned=pinned)
