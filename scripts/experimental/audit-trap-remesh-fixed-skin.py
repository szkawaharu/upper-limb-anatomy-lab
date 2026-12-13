"""Fixed 45-degree skin diagnostic; never a browser or release candidate."""
import hashlib, json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, coo_matrix, hstack, vstack
from volumetric_reference import Solid
items=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
fixture=items/'pilot/reference'
c=np.load(fixture/'cage.npz',allow_pickle=False)
s=np.load(fixture/'conforming.npz',allow_pickle=False)
rest=c['nodes']; faces=c['sourceFaces']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
scale=float(c['worldUnitsPerMm']); center=c['centerWorld']; n=len(c['sourcePoints'])
assert scale==.00555 and n==23187 and len(faces)==46402 and np.array_equal(rest[:n],s['points'])

from rtree import index
area=items/'remesh-fixed-skin';area.mkdir(exist_ok=True)
with np.load(items/'remesh'/'rest-alternative.npz',allow_pickle=False) as z:
    rest2=z['nodes'];T2=z['tets']
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['pinned'],fixed)
assert np.array_equal(rest2[:n],rest[:n])
src=items/'previous'/'45-56-isochoric-strain.npz'
proof=read(src.parent/'wide-study.json')
assert proof['file']==src.name and proof['gridSha256']=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61' and sha(src)==proof['sha256']
with np.load(src,allow_pickle=False) as z:
    assert z['angles'][0]==45 and np.array_equal(z['faces'],faces)
    base=z['nodes'][0].astype(float)

# Locate each new internal vertex in the exact legacy rest volume. At a
# shared face the interpolation is unique, so choose a deterministic cell.
T=solid.tets; p=rest[T]
lo,hi=p.min(1)-1e-10,p.max(1)+1e-10
props=index.Property();props.dimension=3
tree=index.Index(((i,tuple(np.r_[a,b]),None) for i,(a,b) in enumerate(zip(lo,hi))),properties=props)
loc=[]; weights=[]; err=[]
for x in rest2[n:]:
    ids=np.array(sorted(tree.intersection(tuple(np.r_[x,x]))),dtype=int)
    assert len(ids),'Missing containing bounding box'
    lamb=np.einsum('tij,tj->ti',solid.inverse[ids],x-p[ids,0])
    bary=np.c_[1-lamb.sum(1),lamb]
    pick=np.argmax(bary.min(1))
    b=bary[pick];t=ids[pick]
    assert b.min()>=-1e-8,'Outside of original volume'
    e=float(np.linalg.norm(b@p[t]-x))
    assert e<1e-8
    loc.append(t);weights.append(b);err.append(e)
base2=np.vstack([base[:n],np.einsum('ai,aij->aj',np.array(weights),base[T[np.array(loc)]])])
assert np.array_equal(base2[:n],base[:n])

v=Solid(rest2,T2,fixed)
T=v.tets
ref_det=np.linalg.det(v.edges(rest2))
assert (np.abs(ref_det)>0).all()
k=(T>=n).sum(1)
mutable=np.flatnonzero(k>0)
def jac(x):
    a,b,c=v.edges(x).transpose(0,2,1)
    g=np.stack([np.cross(b,c),np.cross(c,a),np.cross(a,b)],axis=1)/ref_det[:,None,None]
    g=np.concatenate([-g.sum(1,keepdims=True),g],axis=1)
    ii,jj=np.nonzero(T>=n)
    cols=(T[ii,jj]-n)[:,None]*3+np.arange(3)
    D=coo_matrix((g[ii,jj].ravel(),(np.repeat(ii,3),cols.ravel())),shape=(len(T),3*(len(x)-n))).tocsr()
    return D[mutable]
def volume(x):
    return np.linalg.det(v.edges(x))/ref_det
def report(x):
    j=volume(x.astype('f4').astype(float))
    return [dict(interiorNodes=i,count=int(m.sum()),minJ=float(j[m].min()),maxJ=float(j[m].max()),
                 inversion=int((j[m]<=0).sum()),outside=int(((j[m]<.95)|(j[m]>1.05)).sum()))
            for i in range(5) if (m:=k==i).any()]
out={'before':report(base2),'exactSkin':True,'releaseEligible':False,'trials':[]}
def save():
    print('FIXED_SKIN_FEASIBILITY '+json.dumps(out,allow_nan=False),flush=True)
    (area/'feasibility.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
save()
# An all-surface element has zero degrees of freedom in this test. Its
# violations are independent of any numerical method for fitting interiors.
# Fit the mutable subset anyway; measure whether it introduces residual
# failure beyond that rigid obstruction. Tighten nominal bounds for rounding.
def err(j):
    return max(float(np.max(.9501-j)),float(np.max(j-1.0499)),0.0)
z=base2.copy()
for stage in range(10):
    J=volume(z)[mutable]
    before=err(J)
    if before<=1e-7: break
    D=jac(z); M=len(mutable)
    # Check analytical Jacobian independently before entrusting an LP.
    if stage==0:
        d=np.sin(np.arange(D.shape[1])).reshape(-1,3)
        zz=z.copy();zz[n:]+=1e-7*d
        dJ=(volume(zz)[mutable]-J)/1e-7
        np.testing.assert_allclose(dJ,D@d.ravel(),atol=2e-4,rtol=1e-4)
    col=csr_matrix(-np.ones((M,1)))
    A=vstack([hstack([D,col]),hstack([-D,col])],format='csr')
    radius=[.05,.15,.4][min(stage//2,2)]
    result=linprog(np.r_[np.zeros(D.shape[1]),1.],A_ub=A,
        b_ub=np.r_[1.0499-J,J-.9501],bounds=[(-radius,radius)]*D.shape[1]+[(0,None)],
        method='highs',options={'time_limit':45})
    row=dict(stage=stage,radiusMm=radius,before=before,solverStatus=int(result.status))
    out['trials'].append(row)
    if result.success:
        row['linearizedSlack']=float(result.fun)
        dz=result.x[:-1].reshape(-1,3)
        options=[]
        for fraction in (1.,.5,.25,.125):
            q=z.copy();q[n:]+=fraction*dz
            options.append((err(volume(q)[mutable]),fraction,q))
        after,fraction,q=min(options,key=lambda x:x[0])
        row.update(after=after,fraction=fraction)
        if after<before-1e-9: z=q
    assert np.array_equal(z[:n],base2[:n])
    out['after']=report(z)
    save()
