import hashlib,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from linear_volume_band import certify
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
history='midrange-audit/remesh-diagnostic-poses.npz'
assert sha(history)=='857f660bcda2f8c4da7380f717b72f95d36ed7f4951e8d578fcb0b1e5771ddd9'
assert sha('reference-density-envelopes.npz')=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
assert sha('binding-cell-refined.npz')=='e5bd2e4d335a2da469b83d0a5473171efd10c23bac88d1c1a337c17490c84de6'
a=np.load('reference-density-envelopes.npz');p=np.load(history)
T,F,L,H,M=[a[k].copy() for k in ('tets','faces','massLower','massUpper','diagnosticBalancedMass')]
m=np.load('binding-cell-refined.npz');L[m['ids']],H[m['ids']]=m['bounds'].T
P=p['nodes'][:3].astype(float)
assert p['angles'][:3].tolist()==[45,46,47] and np.array_equal(F,p['faces'])
assert np.array_equal(P[0].astype('f4'),a['nodes'].astype('f4'))
protected=a['classes']>=0; protected[np.unique(F)]=True
def vg(x):
    A,B,C=np.moveaxis(x[:,1:]-x[:,:1],1,0)
    g=np.stack((np.cross(B,C),np.cross(C,A),np.cross(A,B)),axis=1)/6
    v=(A*g[:,0]).sum(1)
    return v,np.concatenate((-g.sum(1,keepdims=True),g),axis=1)
def flags(x,y):
    A=(x[T[:,1:]]-x[T[:,:1]]).swapaxes(1,2)
    B=(y[T[:,1:]]-y[T[:,:1]]).swapaxes(1,2)
    def f(m,lo,hi):
        scale=np.cbrt(6*m)[:,None,None]
        return np.asarray(certify(A/scale,B/scale,lower=lo,upper=hi)['unresolvedIds'],int)
    return [f(M,1e-8,1e6),f(M,.95,1.05),np.union1d(f(L,-1e6,1.05),f(H,.95,1e6))]
before=[flags(x,y) for x,y in zip(P[:-1],P[1:])]
bad=before[0][1]; assert len(bad)==1
i=int(bad[0]); row=T[i]; movable=row[~protected[row]]
v,grad=vg(P[1][T])
print(json.dumps(dict(cell=i,vertices=row.tolist(),movable=movable.tolist(),ratio45=float(vg(P[0][T[i:i+1]])[0][0]/M[i]),ratio46=float(v[i]/M[i]),ratio47=float(vg(P[2][T[i:i+1]])[0][0]/M[i]),massEnvelope=[float(L[i]),float(H[i])],massEstimate=float(M[i]),prior=list(map(len,before[0])))),flush=True)
# The failing cell has one unpinned vertex and it lies on the skin.
# Permit its immediate non-pinned support to redistribute volume.
free=np.unique(T[np.isin(T,[1063]).any(1)])
free=free[a['classes'][free]<0]; assert 1063 in free
affected=np.flatnonzero(np.isin(T,free).any(1)); tt=T[affected]; n=3*len(free)
rr,cc=np.where(np.isin(tt,free)); col=(3*np.searchsorted(free,tt[rr,cc,None])+np.arange(3)).ravel()
D=np.zeros((len(tt),n));D[np.repeat(rr,3),col]=(grad[affected[rr],cc]/M[affected[rr],None]).ravel()
R=v[affected]/M[affected]; j=np.flatnonzero(affected==i).item()
skin=np.isin(free,np.unique(F))
print(json.dumps(dict(free=len(free),skin=int(skin.sum()),affected=len(affected))),flush=True)
A=[];b=[]
for lo,hi in [(.95*np.ones(len(tt)),1.05*np.ones(len(tt))),
              (.95*L[affected]/M[affected],1.05*H[affected]/M[affected]),
              (.95*H[affected]/M[affected],1.05*L[affected]/M[affected]),
              (1e-7*np.ones(len(tt)),1e4*np.ones(len(tt)))]:
    ok=(R>=lo)&(R<=hi)
    for sign,gap in [(-1,R[ok]-lo[ok]),(1,hi[ok]-R[ok])]:
        A.extend(sign*D[ok]);b.extend(gap-np.minimum(.70*gap,1e-4))
k=np.flatnonzero(affected==16233).item()
A.append(-D[k]);b.append(R[k]-.95030)
for target in [.9501]:
    cap=np.repeat(np.where(skin,.10,.25),3)
    AA=np.c_[np.vstack([A,-D[j]]),np.zeros((len(A)+1,n))]; bb=np.r_[b,R[j]-target]
    E=np.eye(n)
    box=np.c_[np.r_[E,-E],-np.r_[E,E]]
    weights=np.repeat(np.where(skin,5.,1.),3)
    res=linprog(np.r_[np.zeros(n),weights],A_ub=np.r_[AA,box],b_ub=np.r_[bb,np.zeros(2*n)],bounds=list(zip(-cap,cap))+list(zip(0*cap,cap)),method='highs')
    print(json.dumps(dict(target=target,lp=bool(res.success),message=res.message)),flush=True)
    if not res.success:continue
    step=res.x[:n].reshape(-1,3); X=P.copy();X[1,free]=(X[1,free]+step).astype('f4')
    assert np.array_equal(X[[0,2]],P[[0,2]]) and np.array_equal(X[:,a['classes']>=0],P[:,a['classes']>=0])
    post=[flags(x,y) for x,y in zip(X[:-1],X[1:])]
    back=[flags(y,x) for x,y in zip(X[:-1],X[1:])]
    assert all(np.array_equal(u,v0) for aa,bb in zip(post,back) for u,v0 in zip(aa,bb))
    added=[[np.setdiff1d(y,x).tolist() for x,y in zip(a0,b0)] for a0,b0 in zip(before,post)]
    print(json.dumps(dict(target=target,changedSkin=int(np.any(step[skin]!=0,axis=1).sum()),maxSkinMm=float(np.linalg.norm(step[skin],axis=1).max()),added=added,ratio46=float(vg(X[1][T[i:i+1]])[0][0]/M[i]),after=[list(map(len,xx)) for xx in post])),flush=True)
    if len(post[0][1])==0 and not any(x for row in added for x in row):
        fn='midrange-audit/first-step-ring-trial.npz'
        np.savez_compressed(fn,nodes=X.astype('f4'),angles=p['angles'][:3],faces=F)
        print(json.dumps(dict(candidateSha=sha(fn),estimated45to46Cleared=True,volumeCertified=False,releaseEligible=False)),flush=True)
        break


import hashlib,json
from pathlib import Path
import numpy as np
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
p=Path('midrange-audit/first-step-ring-trial.npz')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='c15f6671d8df98c5108e3bf07dae797ad1017be55779c18247973a2fe6cd40a0'
d=np.load(p)
X,F,A=(d[k] for k in ('nodes','faces','angles'))
assert list(A)==[45,46,47] and F.shape==(46402,3)
checks=[]
for a,b in ((0,1),(1,2),(2,1),(1,0)):
    k=screen_linear_motion(X[a].astype(float),X[b].astype(float),F)
    h=audit_shared_motion(X[a].astype(float),X[b].astype(float),F)
    row=dict(angle=[int(A[a]),int(A[b])],distinct=k['unresolvedCount'],shared=sum(z['unresolvedCount'] for z in h['groups']),
        details=k['unresolved'][:10],sharedDetails=[v['unresolved'][:10] for v in h['groups']])
    checks.append(row)
    print(json.dumps(row,allow_nan=False),flush=True)

print(json.dumps(dict(allSurfacePairsCleared=all(r['distinct']==r['shared']==0 for r in checks),boneContactCertified=False,volumeCertified=False,releaseEligible=False)),flush=True)
