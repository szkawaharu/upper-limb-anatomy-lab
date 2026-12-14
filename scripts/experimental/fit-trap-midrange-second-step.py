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
seed=np.load('midrange-audit/first-step-ring-trial.npz')
assert sha('midrange-audit/first-step-ring-trial.npz')=='c15f6671d8df98c5108e3bf07dae797ad1017be55779c18247973a2fe6cd40a0'
P=np.concatenate([seed['nodes'][1:],p['nodes'][3:4]],axis=0).astype(float)
assert p['angles'][:3].tolist()==[45,46,47] and np.array_equal(F,p['faces'])
assert p['angles'][1:4].tolist()==[46,47,48]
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
bad=before[0][1]
assert bad.tolist()==[37996,49969,80710,82894]
v,grad=vg(P[1][T])
free=np.unique(T[np.isin(T,[223,10951,1284,1063]).any(1)])
free=free[a['classes'][free]<0]
affected=np.flatnonzero(np.isin(T,free).any(1)); tt=T[affected]; n=3*len(free)
rr,cc=np.where(np.isin(tt,free)); col=(3*np.searchsorted(free,tt[rr,cc,None])+np.arange(3)).ravel()
D=np.zeros((len(tt),n));D[np.repeat(rr,3),col]=(grad[affected[rr],cc]/M[affected[rr],None]).ravel()
R=v[affected]/M[affected]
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
for cell in (1978,27080):
    [j]=np.flatnonzero(affected==cell)
    A.append(-D[j]); b.append(R[j]-.95065)
for margin in [.0001,.0003]:
    target=.95+margin
    cap=np.repeat(np.where(np.isin(free,T[51850]),0.,np.where(skin,.15,.3)),3)
    
    ids=np.searchsorted(affected,bad)
    sign=np.where(R[ids]<.95,-1,1)
    target4=np.where(sign<0,target,1.05-margin)
    AA=np.c_[np.vstack([A,sign[:,None]*D[ids]]),np.zeros((len(A)+4,n))]; bb=np.r_[b,sign*(target4-R[ids])]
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
    print(json.dumps(dict(target=target,changedSkin=int(np.any(step[skin]!=0,axis=1).sum()),maxSkinMm=float(np.linalg.norm(step[skin],axis=1).max()),added=added,after=[list(map(len,xx)) for xx in post])),flush=True)
    if len(post[0][1])==0 and not any(x for row in added for x in row):
        fn='midrange-audit/second-step-ring-trial.npz'
        np.savez_compressed(fn,nodes=X.astype('f4'),angles=p['angles'][1:4],faces=F)
        print(json.dumps(dict(candidateSha=sha(fn),estimated46to47Cleared=True,volumeCertified=False,releaseEligible=False)),flush=True)
        break

