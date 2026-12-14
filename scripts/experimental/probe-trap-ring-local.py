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
x=p['nodes'][-1].astype(float)
f,t,m,L,H=[a[k] for k in ('faces','tets','diagnosticBalancedMass','massLower','massUpper')]
j=89203; free=t[j]
assert free.tolist()==[2369,2663,2664,2662] and (a['classes'][free]<0).all()
ring=np.unique(f[[41314,41329]])
protected=np.unique(f[np.isin(f,ring).any(1)])
assert np.isin(free,protected).all()
touched=np.flatnonzero(np.isin(t,free).any(1))
fi=np.flatnonzero(np.isin(f,free).any(1))
target=int(np.flatnonzero(touched==j).item())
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
            r=np.zeros((4,3))
            if v in co:r[co[v]]-=n
            if w in co:r[co[w]]+=n
            if not r.any():continue
            rows.append(r.ravel());bounds.append(max(2e-8,.35*b)-(x[w]-x[v])@n)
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
    globalBefore=scores(global0,np.arange(len(t))),selected=[v0[target]/H[j],v0[target]/L[j]])),flush=True)
best=None
for cap in (.03,.08,.15):
    lin,pairs=pair_bound(cap)
    def r(d): return volumes(deform(d),touched)/m[touched]
    def obj(d):
        v=r(d); q=v-np.clip(v,.95,1.05)
        return float(q@q+.8*(d@d))
    def guard(d):
        v=r(d)
        return np.r_[v-.12, v[target]-.95001*H[j]/m[j],1.04999*L[j]/m[j]-v[target]]
    result=minimize(obj,np.zeros(12),method='SLSQP',bounds=Bounds(-cap,cap),
        constraints=[lin,{'type':'ineq','fun':guard}],options=dict(ftol=2e-12,maxiter=75))
    y=deform(result.x).astype('f4').astype(float);delta=y[free]-x[free]
    assert np.array_equal(np.delete(y,free,0),np.delete(x,free,0))
    v=volumes(y,touched); exact=exact_test(y); total=volumes(y,np.arange(len(t)))
    row=dict(cap=cap,linearPairs=pairs,optimized=bool(result.success),status=result.message,maxMoveMm=float(np.linalg.norm(delta,axis=1).max()),
        local=scores(v,touched),globalAfter=scores(total,np.arange(len(t))),selected=[v[target]/H[j],v[target]/L[j]],**exact)
    print(json.dumps(row),flush=True)
    if result.success and row['selected'][0]>=.95 and row['selected'][1]<=1.05 and not any(z for k,z in exact.items() if k.startswith('unresolved')) and row['globalAfter']['inverted']==0:
        if best is None or row['maxMoveMm']<best[0]:
            best=(row['maxMoveMm'],y)
if best:
    np.savez_compressed('ring-local-static-only.npz',angle=90.,nodes=best[1].astype('f4'),faces=f)
