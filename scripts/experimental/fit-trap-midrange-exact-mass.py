"""Prove single-source material bounds and fit two verified midrange excesses."""
from contextlib import redirect_stdout
from pathlib import Path
import os


def exact_scan(cage_path):
    from fractions import Fraction as Q
    from math import comb
    from itertools import product
    import hashlib,json,numpy as np
    from pathlib import Path
    def load(p,d=None):
        if d: assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==d
        return np.load(p,allow_pickle=False)
    o=load(cage_path)
    q=load('quality-45.npz','d29d81e4c174497c32a5c09b854ca610b6f73536c6f5f9476c378a0c44dcfb82')
    a=load('reference-density-envelopes.npz','7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2')
    p=load('midrange-audit/first-step-ring-trial.npz','c15f6671d8df98c5108e3bf07dae797ad1017be55779c18247973a2fe6cd40a0')
    assert np.array_equal(o['tets'],q['oldTets']) and np.array_equal(q['tets'],a['tets']) and np.array_equal(q['nodes'],a['nodes'])
    old=q['old45'][q['oldTets']]; old_ref=o['nodes'][o['tets']]
    om,ox=old.min(axis=1),old.max(axis=1)
    def frac(a):return [[Q(float(e)) for e in row] for row in a]
    def sub(u,v):return [a-b for a,b in zip(u,v)]
    def determinant(a,b,c):return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
    def edges(t):return [sub(x,t[0]) for x in t[1:]]
    def dv(t):return determinant(*edges(t))
    def contained(t,x):
        U=edges(t);J=determinant(*U)
        assert J!=0
        def signs(v):
            z=sub(v,t[0])
            w=[determinant(*[z if l==k else U[l] for l in range(3)])/J for k in range(3)]
            return min([1-sum(w),*w])
        return min(map(signs,x))
    from linear_volume_band import certify
    t=a['tets']; P=p['nodes'][:2].astype(float)
    A,B=[(x[t[:,1:]]-x[t[:,:1]]).swapaxes(1,2) for x in P]
    L,H=[a[k].copy() for k in ('massLower','massUpper')]
    r=load('binding-cell-refined.npz','e5bd2e4d335a2da469b83d0a5473171efd10c23bac88d1c1a337c17490c84de6')
    L[r['ids']],H[r['ids']]=r['bounds'].T
    def unresolved(m,lo,hi):
        scale=np.cbrt(6*m)[:,None,None]
        return certify(A/scale,B/scale,lower=lo,upper=hi)['unresolvedIds']
    cells=np.union1d(unresolved(H,.95,1e6),unresolved(L,-1e6,1.05))
    assert len(cells)==3883
    clear=[]; multi=[]; failed=[]
    for k0 in cells:
        k=int(k0)
        T=a['tets'][k]; x=a['nodes'][T]
        mn,mx=x.min(0),x.max(0)
        sl=np.flatnonzero((om[:,0]<=mn[0])&(ox[:,0]>=mx[0]))
        ids=sl[((om[sl,1:]<=mn[1:])&(ox[sl,1:]>=mx[1:])).all(1)]
        xr=frac(x)
        options=[(int(i),contained(frac(old[i]),xr)) for i in ids]
        approved=[(i,g) for i,g in options if g>=0]
        if len(approved)!=1:
            multi.append(k);continue
        i,margin=approved[0]; posed0=dv(frac(old[i]));rest0=dv(frac(old_ref[i]));V=dv(xr)
        assert posed0>0 and rest0>0 and V>0
        mass=V*rest0/posed0
        assert Q(float(a['massLower'][k]))<=mass/6<=Q(float(a['massUpper'][k]))
        ed=[edges(frac(y[T])) for y in p['nodes'][:2]]
        coeff=[sum(determinant(*(ed[c][n] for n,c in enumerate(sel))) for sel in product(range(2),repeat=3) if sum(sel)==j)/comb(3,j)/mass for j in range(4)]
        pass0=all(Q(95,100)<=v<=Q(105,100) for v in coeff)
        (clear if pass0 else failed).append(k)
        print(json.dumps(dict(cell=k,oldCell=i,exactlyContained=True,minBarycentricCoordinate=float(margin),mass=float(mass/6),bernsteinRatio=list(map(float,coeff)),certifiedBand=pass0)),flush=True)

    print(json.dumps(dict(total=len(cells),cleared=len(clear),withinCellButFailed=failed,notContained=len(multi),clearedVolume=float(a['posedVolume'][clear].sum()),clearedWeightShare=float(a['posedVolume'][clear].sum()/a['posedVolume'][cells].sum()))),flush=True)


def fit():
    import hashlib,json
    from pathlib import Path
    import numpy as np
    from scipy.optimize import linprog
    from linear_volume_band import certify
    r=Path('midrange-audit')
    sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    assert sha('reference-density-envelopes.npz')=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
    assert sha('binding-cell-refined.npz')=='e5bd2e4d335a2da469b83d0a5473171efd10c23bac88d1c1a337c17490c84de6'
    assert sha(r/'first-step-ring-trial.npz')=='c15f6671d8df98c5108e3bf07dae797ad1017be55779c18247973a2fe6cd40a0'
    assert sha(r/'second-step-ring-trial.npz')=='6f757736ea2903ee55e6d7d711d7a96d5f9d337014659a02d51b5ed2e6866d2e'
    a=np.load('reference-density-envelopes.npz');z=np.load(r/'first-step-ring-trial.npz');z2=np.load(r/'second-step-ring-trial.npz')
    assert np.array_equal(z['nodes'][1],z2['nodes'][0])
    P=np.concatenate((z['nodes'][:1],z2['nodes'])).astype(float)
    T,F,L,H,M=[a[k].copy() for k in ('tets','faces','massLower','massUpper','diagnosticBalancedMass')]
    assert np.array_equal(F,z['faces']) and np.array_equal(F,z2['faces'])
    pins=a['classes']>=0; skin=np.isin(np.arange(len(P[0])),np.unique(F))
    d=np.load('binding-cell-refined.npz');L[d['ids']],H[d['ids']]=d['bounds'].T
    read=[json.loads(l) for l in (r/'exact-containment-scan.jsonl').read_text().splitlines()]
    assert read[-1]['total']==3883 and read[-1]['cleared']==661
    ids=np.asarray([q['cell'] for q in read[:-1]])
    mass=np.asarray([q['mass'] for q in read[:-1]])
    assert np.array_equal(np.sort(ids[[not q['certifiedBand'] for q in read[:-1]]]),[70097,79076])
    # Use the rounded interval conservatively around rounded exact-rational masses.
    WL=mass-1e-12; WH=mass+1e-12
    assert np.all(WL>=L[ids]-1e-10) and np.all(WH<=H[ids]+1e-10)
    bad=np.array([70097,79076])
    pos=np.searchsorted(ids,bad)
    target_nodes=np.unique(T[bad]);target_nodes=target_nodes[~pins[target_nodes]]
    def vg(x):
        A,B,C=np.moveaxis(x[:,1:]-x[:,:1],1,0)
        g=np.stack((np.cross(B,C),np.cross(C,A),np.cross(A,B)),axis=1)/6
        v=(A*g[:,0]).sum(1)
        return v,np.concatenate((-g.sum(1,keepdims=True),g),axis=1)
    def flags(x,y):
        A=(x[T[:,1:]]-x[T[:,:1]]).swapaxes(1,2)
        B=(y[T[:,1:]]-y[T[:,:1]]).swapaxes(1,2)
        def check(m,lo,hi,rows=None):
            sc=np.cbrt(6*m)[:,None,None]
            U,V=(A,B) if rows is None else (A[rows],B[rows])
            return np.asarray(certify(U/sc,V/sc,lower=lo,upper=hi)['unresolvedIds'],int)
        return [check(M,1e-8,1e6),check(M,.95,1.05),np.union1d(check(L,-1e6,1.05),check(H,.95,1e6)),
                ids[np.union1d(check(WL,-1e6,1.05,ids),check(WH,.95,1e6,ids))]]
    before=[flags(x,y) for x,y in zip(P[:2],P[1:3])]
    print('BASE',[(list(map(len,a0)),a0[-1].tolist()) for a0 in before],flush=True)
    v,g=vg(P[1][T]); R=v/M
    print('EXACT_RATIOS',[[float(vg(x[T[bad]])[0][i]/mass[pos[i]]) for i in range(2)] for x in P],flush=True)
    for rings in (1,2):
        free=target_nodes
        for _ in range(rings):
            free=np.unique(T[np.isin(T,free).any(1)]);free=free[~pins[free]]
        touched=np.flatnonzero(np.isin(T,free).any(1)); n=3*len(free)
        tt=T[touched]; row,j=np.where(np.isin(tt,free))
        col=(3*np.searchsorted(free,tt[row,j,None])+np.arange(3)).ravel()
        D=np.zeros((len(tt),n));D[np.repeat(row,3),col]=(g[touched[row],j]/M[touched[row],None]).ravel()
        A=[];b=[]; rr=R[touched]
        for lo,hi in [(np.full(len(tt),.95),np.full(len(tt),1.05)),(.95*L[touched]/M[touched],1.05*H[touched]/M[touched]),
                     (.95*H[touched]/M[touched],1.05*L[touched]/M[touched]),(np.full(len(tt),1e-7),np.full(len(tt),1e4))]:
            ok=(rr>=lo)&(rr<=hi)
            for sign,gap in [(-1,rr[ok]-lo[ok]),(1,hi[ok]-rr[ok])]:
                A.extend(sign*D[ok]);b.extend(gap-np.minimum(.70*gap,.0001))
        exact, ix, qi=np.intersect1d(touched,ids,return_indices=True)
        for j,k,l in zip(exact,ix,qi):
            lo=.95*WH[l]/M[j];hi=1.05*WL[l]/M[j]
            if rr[k]>=lo:
                gap=rr[k]-lo;A.append(-D[k]);b.append(gap-min(.70*gap,.0001))
            if rr[k]<=hi:
                gap=hi-rr[k];A.append(D[k]);b.append(gap-min(.70*gap,.0001))
        # Keep 82894 above its independently confirmed lower bound.
        [k]=np.flatnonzero(touched==82894)
        A.append(-D[k]);b.append(rr[k]-.95008)
        for margin in (.00006,.00016,.00032):
            ix=np.searchsorted(touched,bad);cap=np.repeat(np.where(skin[free],.04,.09),3)
            AA=np.c_[np.vstack([A,D[ix]]),np.zeros((len(A)+len(bad),n))]
            bb=np.r_[b,(1.05-margin)*WL[pos]/M[bad]-R[bad]]
            I=np.eye(n); box=np.c_[np.r_[I,-I],-np.r_[I,I]]
            prior=np.repeat(np.where(skin[free],4.,1.),3)
            res=linprog(np.r_[np.zeros(n),prior],A_ub=np.r_[AA,box],b_ub=np.r_[bb,np.zeros(2*n)],
                        method='highs',bounds=list(zip(-cap,cap))+list(zip(0*cap,cap)))
            print(json.dumps(dict(rings=rings,free=len(free),touched=len(touched),margin=margin,linearFeasible=bool(res.success))),flush=True)
            if not res.success:continue
            X=P.copy();X[1,free]=(X[1,free]+res.x[:n].reshape(-1,3)).astype('f4')
            assert np.array_equal(X[:,pins],P[:,pins]) and np.array_equal(X[[0,2,3]],P[[0,2,3]])
            forward=[flags(x,y) for x,y in zip(X[:2],X[1:3])]
            reverse=[flags(y,x) for x,y in zip(X[:2],X[1:3])]
            assert all(np.array_equal(u,v) for a0,b0 in zip(forward,reverse) for u,v in zip(a0,b0))
            new=[[np.setdiff1d(y,x).tolist() for x,y in zip(a0,b0)] for a0,b0 in zip(before,forward)]
            print(json.dumps(dict(new=new,after=[list(map(len,b0)) for b0 in forward],exactAfter=[b0[-1].tolist() for b0 in forward],maxSkinMm=float(np.linalg.norm(X[1,skin]-P[1,skin],axis=1).max()))),flush=True)
            if not any(y for a0 in new for y in a0) and not np.intersect1d(bad,forward[0][-1]).size:
                out=r/'midrange-exact-mass-trial.npz';np.savez_compressed(out,nodes=X.astype('f4'),faces=F,angles=[45,46,47,48])
                print(json.dumps(dict(candidateSha=sha(out),volumeCertified=False,releaseEligible=False)),flush=True)
                raise SystemExit(0)


if __name__=='__main__':
    dest=Path('midrange-audit/exact-containment-scan.jsonl')
    tmp=dest.with_suffix('.tmp')
    with tmp.open('w') as stream, redirect_stdout(stream):
        exact_scan(os.environ.get('MIDRANGE_CAGE_PATH','../pilot/reference/cage.npz'))
    tmp.replace(dest)
    fit()
