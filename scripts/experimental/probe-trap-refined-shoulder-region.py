"""Refine twenty-two pinched material intervals, not a release certificate."""
import hashlib,json
from pathlib import Path
import numpy as np
m='reference-density-envelopes.npz'; q='quality-45.npz'
assert hashlib.sha256(Path(m).read_bytes()).hexdigest()=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
assert hashlib.sha256(Path(q).read_bytes()).hexdigest()=='d29d81e4c174497c32a5c09b854ca610b6f73536c6f5f9476c378a0c44dcfb82'
with np.load(m,allow_pickle=False) as z:
    nodes=z['nodes']; T=z['tets']; volume=z['posedVolume']; mlo=z['massLower']; mhi=z['massUpper']
with np.load(q,allow_pickle=False) as z:
    assert np.array_equal(T,z['tets']) and np.array_equal(nodes,z['nodes'])
    old=z['old45'][z['oldTets']]; old_j=z['oldJ45']
old_min=old.min(1);old_max=old.max(1)
oi=np.linalg.inv((old[:,1:]-old[:,:1]).swapaxes(1,2)); dens=1/old_j
tol=2e-7;eps=1e-8
pairs=np.array([(a,b) for a in range(4) for b in range(a+1,4)])
def bary(ids,v):
    a=np.einsum('nij,nkj->nki',oi[ids],v[None]-old[ids,:1],optimize=True)
    return np.concatenate([a,1-a.sum(axis=2,keepdims=True)],axis=2)
def bounds(cell):
    x=nodes[T[cell]]
    ids=np.flatnonzero(((old_min <= x.max(0)+eps)&(old_max>=x.min(0)-eps)).all(1))
    # Preserve the outer mass intervals as a fallback whenever the old
    # enclosure cannot be narrowed for a partition cell.
    outer=np.array([mlo[cell],mhi[cell]])/volume[cell]
    todo=[(x,ids,0,1.)]
    mass=np.zeros(2);splits=0;ambiguous=0.
    while todo:
        z,ids,depth,w=todo.pop()
        a=bary(ids,z)
        keep=np.all(a.max(axis=1)>=-tol,axis=1)
        poss=ids[keep]
        if len(poss)==0:
            a1,b1=outer
        elif len(poss)==1:
            a1=b1=dens[poss[0]]
        else:
            interior=poss[np.all(a[keep]>tol,axis=(1,2))]
            if len(interior)==1:
                a1=b1=dens[interior[0]]
            else:
                a1,b1=float(dens[poss].min()),float(dens[poss].max())
                if depth<13 and b1-a1>.001:
                    d=z[pairs[:,0]]-z[pairs[:,1]]
                    i,j=pairs[np.argmax(np.einsum('ki,ki->k',d,d))]
                    mid=(z[i]+z[j])*.5
                    left=z.copy();left[i]=mid
                    right=z.copy();right[j]=mid
                    todo.append((left,poss,depth+1,.5*w))
                    todo.append((right,poss,depth+1,.5*w))
                    splits+=1
                    continue
        if b1>a1:ambiguous+=w
        mass+=w*np.array([a1,b1])
    # Clamp by independent coarse bounds only if both enclosures overlap.
    mm=np.array([(mass[0]-1e-9)*volume[cell],(mass[1]+1e-9)*volume[cell]])
    zlo,zhi=max(mlo[cell],mm[0]),min(mhi[cell],mm[1])
    assert zlo<=zhi
    return zlo,zhi,splits,ambiguous

ids=np.asarray([7664, 9960, 10172, 12838, 18026, 32565, 38997, 42522, 61484, 63549, 63732, 63757, 67319, 71167, 72879, 74831, 75072, 75095, 83979, 86509, 87693, 89203],dtype=int)
assert len(ids)==22 and np.isin([38997,89203],ids).all()
vals=[]
for cell in ids:
    lo,hi,k,u=bounds(cell); vals.append([lo,hi])
    print(json.dumps(dict(id=int(cell),baseRatioWidth=float((mhi[cell]-mlo[cell])/volume[cell]),
    ratioWidth=float((hi-lo)/volume[cell]),expandedTargetUpper=float(1.05*lo),splits=k,ambiguousFraction=u)),flush=True)
np.savez_compressed('binding-cell-refined.npz',ids=ids,bounds=np.asarray(vals))

# --- END FIRST STAGE ---
"""Test only the frozen four-vertex volume defect, without accepting a release."""
from itertools import product
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, minimize
from linear_swept_separation import axes_at,oriented_gaps,certify_batch
from linear_shared_feature import certify_shared

def pinned(name,h):
    if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=h: raise ValueError(name)
    return np.load(name,allow_pickle=False)
a=pinned('reference-density-envelopes.npz','7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2')
p=pinned('diagnostic-passage.npz','633c365b893f3de896a7d9419f7598e9a712b4e0c0f1866d88277a9f4cd5c628')
assert np.array_equal(a['faces'],p['faces']) and p['angles'][-1]==90
with pinned('ring-21-static-only.npz','c7df8749502ff842e4d7e93fad9a0021c8731e31659d697a46ff5117ddca3170') as z:
    x=z['nodes'].astype(float)
assert np.array_equal(x[a['classes']>=0],p['nodes'][-1][a['classes']>=0])
f,t,m,L,H=[a[k] for k in ('faces','tets','diagnosticBalancedMass','massLower','massUpper')]
j=89203; targets=np.array([89203,38997]); seed_free=np.unique(t[targets]); free=seed_free.copy()
assert t[j].tolist()==[2369,2663,2664,2662]
ring=np.unique(f[[41314,41329]])
protected=np.unique(f[np.isin(f,ring).any(1)])
assert np.isin(t[j],protected).all()
reaches=np.isin(t,seed_free).any(1)
neighbors=np.unique(t[reaches]); free=neighbors[a['classes'][neighbors]<0]
assert set(seed_free[a["classes"][seed_free]<0]).issubset(free)
print('free',len(free),flush=True)
touched=np.flatnonzero(np.isin(t,free).any(1))
fi=np.flatnonzero(np.isin(f,free).any(1))
target=np.searchsorted(touched,targets); assert np.array_equal(touched[target],targets)
fx=x[f]; lower=fx.min(1); upper=fx.max(1)
co={int(v):i for i,v in enumerate(free)}
def deform(d):
    y=x.copy(); y[free]+=d.reshape(-1,3);return y
def volumes(y,idx):
    X=y[t[idx]]; E=X[:,1:]-X[:,:1]
    return np.linalg.det(E)/6
def scores(v,idx):
    return dict(estimated=int(((v<.95*m[idx])|(v>1.05*m[idx])).sum()),
        definite=int(((v<.95*L[idx])|(v>1.05*H[idx])).sum()),
        robust=int(((v<.95*H[idx])|(v>1.05*L[idx])).sum()), inverted=int((v<=0).sum()))
def pairs_for(rad):
    return np.asarray(sorted({tuple(sorted((int(i),int(k)))) for i in fi
        for k in np.flatnonzero(((lower<=upper[i]+rad)&(upper>=lower[i]-rad)).all(1)) if k!=i}),int)
def distinct(ij):
    return ij[~np.any(f[ij[:,0],:,None]==f[ij[:,1],None,:],axis=(1,2))]
def pair_bound(cap):
    ij=distinct(pairs_for(2*cap+1e-7))
    A,B=fx[ij[:,0]],fx[ij[:,1]]
    u,valid=axes_at(A,B)
    fwd,rev=oriented_gaps(A,B,u)
    g=np.concatenate((fwd,rev),1)
    g=np.where(np.tile(valid,(1,2)),g,-np.inf)
    k=np.argmax(g,1); gap=g[np.arange(len(g)),k]
    assert (gap>1e-8).all()
    direction=u[np.arange(len(ij)),k%u.shape[1]]*np.where(k<u.shape[1],1.,-1.)[:,None]
    rows=[]; bounds=[]
    for (i,l),n,b in zip(ij,direction,gap):
        for v,w in product(f[i],f[l]):
            r=np.zeros((len(free),3))
            if v in co:r[co[v]]-=n
            if w in co:r[co[w]]+=n
            if not r.any():continue
            rows.append(r.ravel());bounds.append(max(2e-8,.35*b)+6e-6-(x[w]-x[v])@n)
    return LinearConstraint(np.array(rows),bounds,np.inf),len(ij)
def exact_test(y):
    ij=pairs_for(float(np.abs(y-x).max()*2+1e-7))
    dj=distinct(ij)
    ii,jj=dj.T
    bad,info=certify_batch(x[f[ii]],y[f[ii]],x[f[jj]],y[f[jj]])
    full=dict(distinct=len(dj),unresolvedDistinct=len(bad),distinctMin=info['minCertifiedProjectionGapMm'])
    for k in (1,2):
        rows=[]
        for i,l in ij:
            s=np.intersect1d(f[i],f[l])
            if len(s)==k: rows.append((s,np.setdiff1d(f[i],s),np.setdiff1d(f[l],s)))
        S,A,B=map(np.stack,zip(*rows))
        bad,d=certify_shared(x,y,S,A,B)
        full[f'shared{k}']=len(rows);full[f'unresolvedShared{k}']=len(bad)
    return full
v0=volumes(x,touched)
global0=volumes(x,np.arange(len(t)))
print(json.dumps(dict(affectedTets=len(touched),affectedFaces=len(fi),local=scores(v0,touched),
    globalBefore=scores(global0,np.arange(len(t))),selected=[(v0[target]/H[targets]).tolist(),(v0[target]/L[targets]).tolist()])),flush=True)
passing=(v0>=.95*m[touched])&(v0<=1.05*m[touched])
robust=(v0>=.95*H[touched])&(v0<=1.05*L[touched])
assert robust[target[0]] and not robust[target[1]]
defok=(v0>=.95*L[touched])&(v0<=1.05*H[touched])
with np.load('binding-cell-refined.npz',allow_pickle=False) as e:
    assert len(e['ids'])==22
    ii=e['ids']; blo,bhi=e['bounds'].T
    assert np.all((blo>=L[ii])&(bhi<=H[ii])&(blo<=bhi))
    L[ii]=blo;H[ii]=bhi
ix=t[touched]
slots=np.array([[co.get(int(i),-1) for i in row] for row in ix])
rr,cc=np.nonzero(slots>=0)
which=slots[rr,cc]
local_m=m[touched]
def deriv(d):
    Y=deform(d)[ix]
    A,B,C=np.moveaxis(Y[:,1:]-Y[:,:1],1,0)
    g=np.stack((np.cross(B,C),np.cross(C,A),np.cross(A,B)),axis=1)/6
    G=np.concatenate((-g.sum(1,keepdims=True),g),axis=1)/local_m[:,None,None]
    J=np.zeros((len(ix),len(free),3))
    J[rr,which]=G[rr,cc]
    return J.reshape(len(ix),-1)
d0=np.zeros(3*len(free)); xdir=np.sin(np.arange(d0.size)*.73)
def vr(d): return volumes(deform(d),touched)/local_m
np.testing.assert_allclose(deriv(d0)@xdir,(vr(1e-6*xdir)-vr(-1e-6*xdir))/2e-6,atol=2e-7,rtol=1e-5)
best=None
for cap in (.035,):
    lin,pairs=pair_bound(cap)
    def r(d): return volumes(deform(d),touched)/m[touched]
    def obj(d):
        v=r(d); q=v-np.clip(v,.95,1.05)
        return float(q@q+.8*(d@d))
    def obj_grad(d):
        v=r(d); q=v-np.clip(v,.95,1.05)
        return 2*q@deriv(d)+1.6*d
    def guard_jac(d):
        b=deriv(d)
        return np.concatenate((b,b[target],-b[target],b[passing],-b[passing],b[robust],-b[robust],b[defok],-b[defok]))
    def guard(d):
        v=r(d)
        volume=v*m[touched]
        return np.r_[v-.12, v[target]-.95010*H[targets]/m[targets],1.04990*L[targets]/m[targets]-v[target],
            v[passing]-.9502,1.0498-v[passing],
            (volume[robust]-.95013*H[touched][robust])/m[touched][robust],
            (1.04987*L[touched][robust]-volume[robust])/m[touched][robust],
            (volume[defok]-.95015*L[touched][defok])/m[touched][defok],
            (1.04985*H[touched][defok]-volume[defok])/m[touched][defok]]
    result=minimize(obj,np.zeros(3*len(free)),method='SLSQP',jac=obj_grad,bounds=Bounds(-cap,cap),
        constraints=[lin,{'type':'ineq','fun':guard,'jac':guard_jac}],options=dict(ftol=2e-12,maxiter=75))
    y=deform(result.x).astype('f4').astype(float);delta=y[free]-x[free]
    assert np.array_equal(np.delete(y,free,0),np.delete(x,free,0))
    now=volumes(y,touched); ratio=now/m[touched]
    new_fail=int(np.sum(passing&((ratio<.95)|(ratio>1.05))))
    new_robust_fail=int(np.sum(robust&((now<.95*H[touched])|(now>1.05*L[touched]))))
    prev_definite=(v0<.95*L[touched])|(v0>1.05*H[touched])
    now_definite=(now<.95*L[touched])|(now>1.05*H[touched])
    new_definite=int((~prev_definite&now_definite).sum())
    lin_min=float(np.min(lin.A@delta.ravel()-lin.lb+6e-6))
    print('newEstimatedFail',new_fail,'newEnvelopeFail',new_robust_fail,'newDefiniteFail',new_definite,
          'roundedLinearClearanceSlackMm',lin_min,flush=True)
    v=volumes(y,touched); exact=exact_test(y); total=volumes(y,np.arange(len(t)))
    row=dict(cap=cap,linearPairs=pairs,optimized=bool(result.success),status=result.message,maxMoveMm=float(np.linalg.norm(delta,axis=1).max()),
        local=scores(v,touched),globalAfter=scores(total,np.arange(len(t))),selected=[(v[target]/H[targets]).tolist(),(v[target]/L[targets]).tolist()],**exact)
    print(json.dumps(row),flush=True)
    # Convergence is diagnostic; verify the rounded feasibility directly.
    # The shape is still ineligible until an independent bone audit.
    if lin_min>=0 and new_fail==new_robust_fail==new_definite==0 and min(row['selected'][0])>=.95 and max(row['selected'][1])<=1.05 and not any(z for k,z in exact.items() if k.startswith('unresolved')) and row['globalAfter']['inverted']==0:
        if best is None or row['maxMoveMm']<best[0]:
            best=(row['maxMoveMm'],y)
if best:
    np.savez_compressed('ring-refined-static-only.npz',angle=90.,nodes=best[1].astype('f4'),faces=f)
