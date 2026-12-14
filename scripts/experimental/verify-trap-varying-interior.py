"""Reproduce independently fitted interior corrections and screen the entire diagnostic path."""


def fit(k0):
    import hashlib,json
    from pathlib import Path
    import numpy as np
    from scipy.sparse import coo_matrix,eye,vstack,kron
    from scipy.sparse.csgraph import connected_components
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix, hstack

    def load(name,h):
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h
        return np.load(name,allow_pickle=False)
    a=load('reference-density-envelopes.npz','7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2')
    p=load('diagnostic-passage.npz','633c365b893f3de896a7d9419f7598e9a712b4e0c0f1866d88277a9f4cd5c628')
    m=load('binding-cell-refined.npz','e5bd2e4d335a2da469b83d0a5473171efd10c23bac88d1c1a337c17490c84de6')
    t,f,L,H,M=(a[k] for k in ('tets','faces','massLower','massUpper','diagnosticBalancedMass'))
    assert np.array_equal(p['faces'],f)
    q0=load('persistent-active-static-samples.npz','f7b9d028c536926f3d73fcc2d3547235261e17be9226e94fa87709f01225bc0c')
    assert np.array_equal(q0['angles'],p['angles']) and np.array_equal(q0['faces'],f)
    P=q0['nodes'].astype(float)
    assert np.array_equal(P[:,a['classes']>=0],p['nodes'][:,a['classes']>=0])
    L[m['ids']],H[m['ids']]=m['bounds'].T
    def volume_grad(x,J=False):
        A,B,C=np.moveaxis(x[:,1:]-x[:,:1],1,0)
        g=np.cross(B,C)/6
        v=(A*g).sum(1)
        if not J:return v
        z=np.stack((g,np.cross(C,A)/6,np.cross(A,B)/6),axis=1)
        return v,np.concatenate((-z.sum(1,keepdims=True),z),axis=1)
    P=P[k0:k0+1]
    Vs=np.stack([volume_grad(x[t]) for x in P])
    mask=(Vs<.95*L)|(Vs>1.05*H)
    defects=np.maximum(.95*L-Vs,0)+np.maximum(Vs-1.05*H,0)
    ids=np.flatnonzero(mask.sum(0)>=1)
    nn,inv=np.unique(t[ids],return_inverse=True)
    inc=coo_matrix((np.ones(4*len(ids)),(np.repeat(np.arange(len(ids)),4),inv.ravel())),shape=(len(ids),len(nn))).tocsr()
    _,lab=connected_components(inc@inc.T)
    region=ids[lab==np.argmax(np.bincount(lab,weights=defects[:,ids].sum(0)))]
    assert len(region)>100
    region_nodes=np.unique(t[region])
    ring=np.unique(f[[41314,41329]])
    keep=(a['classes']>=0)|np.isin(np.arange(len(P[0])),np.unique(f[np.isin(f,ring).any(1)]))
    skin=np.isin(np.arange(len(P[0])),f.ravel())
    incident=np.isin(t,region_nodes).any(1)
    neighbor=np.unique(t[incident])
    print(json.dumps(dict(region=len(region),nodeCount=len(region_nodes),available=int((~keep[region_nodes]).sum()),
          incident=int(incident.sum()),neighborVertices=len(neighbor),share=float(defects[:,region].sum()/defects.sum()))),flush=True)

    # Select the cells contributing the most persistent physical deficit; report
    # spillover on every incident cell at all eleven saved poses.
    bycell=defects[:,region].sum(0)
    path0=(Vs>=.95*M)&(Vs<=1.05*M)
    def0=~mask
    env0=(Vs>=.95*H)&(Vs<=1.05*L)
    for size in (192,):
        chosen=region[np.argsort(-bycell)[:size]]
        free=np.unique(t[chosen]);free=free[~(keep|skin)[free]]
        touched=np.flatnonzero(np.isin(t,free).any(1));tt=t[touched]
        ids0=touched;local=M[touched]
        select=np.isin(touched,chosen)
        slots=np.searchsorted(free,tt)
        row,j=np.nonzero(np.isin(tt,free)); col=(3*slots[row,j,None]+np.arange(3)).ravel()
        N=3*len(free); mats=[];rhs=[]; objective=np.zeros(N)
        for k,z in enumerate(P):
            v,g=volume_grad(z[tt],True)
            v=v/local
            D=coo_matrix(((g[row,j]/local[row,None]).ravel(),(np.repeat(row,3),col)),
              shape=(len(tt),N)).tocsr()
            clo=.95*L[ids0]/local; chi=1.05*H[ids0]/local
            rlo=.95*H[ids0]/local; rhi=1.05*L[ids0]/local
            slope=np.where((v<clo)&select,-local,np.where((v>chi)&select,local,0.))
            objective+=np.asarray(slope@D).ravel()
            for fl,lo,hi in [(path0[k,ids0],np.full(len(tt),.95),np.full(len(tt),1.05)),
                             (def0[k,ids0],clo,chi),(env0[k,ids0],rlo,rhi),
                             (np.ones(len(tt),bool),np.full(len(tt),1e-7),np.full(len(tt),1e3))]:
                sub=D[fl]
                # Guarantee zero stays feasible with a reserve wherever possible.
                gaplo=np.maximum(v[fl]-lo[fl],0);gaphi=np.maximum(hi[fl]-v[fl],0)
                reserve=2e-5
                mats.extend((-sub,sub))
                rhs.extend((gaplo-np.minimum(reserve,.45*gaplo),gaphi-np.minimum(reserve,.45*gaphi)))
        A=vstack(mats,format='csr'); b=np.concatenate(rhs)
        old=defects[:,chosen].sum()
        obj=objective/max(float(np.linalg.norm(objective,np.inf)),1e-12)
        # Keep the smoothness budget modest using separate absolute-displacement
        # variables and a linear total-motion penalty.
        zero=csr_matrix((A.shape[0],N)); I=eye(N,format='csr')
        cap=np.repeat(np.where(skin[free],.020,.045),3)
        rr=linprog(np.r_[obj,np.full(N,.015)],A_ub=vstack([hstack([A,zero]),hstack([I,-I]),hstack([-I,-I])],format='csr'),
           b_ub=np.r_[b,np.zeros(2*N)],bounds=list(zip(-cap,cap))+list(zip(np.zeros(N),cap)),method='highs',
           options={'time_limit':70.})
        print(json.dumps(dict(size=size,vars=N,constraints=A.shape[0],linearSuccess=bool(rr.success),detail=rr.message)),flush=True)
        if not rr.success:continue
        dx=rr.x[:N].reshape(-1,3)
        for alpha in 2.**-np.arange(12):
            Y=P.copy();Y[:,free]+=alpha*dx;Y=Y.astype('f4').astype(float)
            assert np.array_equal(Y[:,keep],P[:,keep])
            v=np.stack([volume_grad(x[t]) for x in Y])
            en=(v>=.95*H)&(v<=1.05*L);de=(v>=.95*L)&(v<=1.05*H);es=(v>=.95*M)&(v<=1.05*M)
            adds=[int((oldmask&~new).sum()) for oldmask,new in ((path0,es),(def0,de),(env0,en))]
            if alpha==1:
                print('activeMisses',[(int(k),int(i),float(v[k,i]/M[i])) for k,i in zip(*np.where(path0&~es))],flush=True)
            if alpha==1 or not any(adds):
                df=np.maximum(.95*L-v,0)+np.maximum(v-1.05*H,0)
                print(json.dumps(dict(size=size,alpha=float(alpha),new=adds,selectedReduction=1-float(df[:,chosen].sum()/old),
                   regionReduction=1-float(df[:,region].sum()/defects[:,region].sum()),
                   globalDefinite=int((~de).sum()),maxMm=float(np.linalg.norm(alpha*dx,axis=1).max()),
                   inverted=int((v<=0).sum()))),flush=True)
            if not any(adds):
                np.savez_compressed(f'diagnostic-angle-{k0}-interior.npz',angles=p['angles'][k0:k0+1],nodes=Y.astype('f4'),faces=f)
                break


def assemble(output):
    import json,sys
    import numpy as np
    p=np.load('persistent-active-static-samples.npz')
    a=np.load('reference-density-envelopes.npz')
    x=p['nodes'].copy(); z=x.copy(); f=p['faces']; t=a['tets']; ang=p['angles']
    protected=(a['classes']>=0); protected[np.unique(f)]=True
    levels=[1.]*7
    assert len(levels)==7
    for k,g in enumerate(levels,1):
        fn=f'diagnostic-angle-{k}-interior.npz'
        with np.load(fn) as y:
            assert np.array_equal(f,y['faces']) and list(y['angles'])==[ang[k]]
            q=y['nodes'][0]; assert q.dtype==x.dtype and np.array_equal(q[protected],x[k,protected])
        z[k]=(x[k].astype(float)+float(g)*(q.astype(float)-x[k])).astype('f4')
    assert np.array_equal(x[:,protected],z[:,protected])
    L,H,M=[a[k].copy() for k in ['massLower','massUpper','diagnosticBalancedMass']]
    m=np.load('binding-cell-refined.npz');L[m['ids']],H[m['ids']]=m['bounds'].T
    before=after=0.; misses=0
    for k,(s,y) in enumerate(zip(x,z)):
        def vol(w):
            z=w[t].astype(float); A,B,C=np.moveaxis(z[:,1:]-z[:,:1],1,0)
            return np.einsum('ij,ij->i',A,np.cross(B,C))/6
        v,w=vol(s),vol(y)
        flags=lambda v:[(v>=.95*M)&(v<=1.05*M),(v>=.95*L)&(v<=1.05*H),(v>=.95*H)&(v<=1.05*L)]
        added=[int(np.count_nonzero(i&~j)) for i,j in zip(flags(v),flags(w))]; misses+=sum(added)
        b,c=[float((np.maximum(.95*L-i,0)+np.maximum(i-1.05*H,0)).sum()) for i in (v,w)]
        before+=b;after+=c
        assert np.all(w>0)
        print(json.dumps(dict(angle=float(ang[k]),added=added,deficitBefore=b,deficitAfter=c,
          definiteBefore=int((~flags(v)[1]).sum()),definiteAfter=int((~flags(w)[1]).sum()))))
    print(json.dumps(dict(relativeImprovement=1-after/before,staticFlags=misses,identicalSkinAndPins=True)))
    assert not misses
    np.savez_compressed(output,nodes=z,angles=ang,faces=f)


def screen(output):
    import json
    import numpy as np
    from linear_volume_band import certify
    a=np.load('reference-density-envelopes.npz');pp=np.load('diagnostic-passage.npz');p=np.load('persistent-active-static-samples.npz')['nodes'].astype(float)
    import sys
    with np.load(output) as z:
        assert np.array_equal(z['angles'],pp['angles']) and np.array_equal(z['faces'],a['faces'])
        q=z['nodes'].astype(float)
    t,M,L,H=[a[k] for k in ('tets','diagnosticBalancedMass','massLower','massUpper')]
    assert np.array_equal(p[:,a['classes']>=0],q[:,a['classes']>=0])
    m=np.load('binding-cell-refined.npz'); L[m['ids']],H[m['ids']]=m['bounds'].T
    def compute(x,y):
        A=(x[t[:,1:]]-x[t[:,:1]]).swapaxes(1,2)
        B=(y[t[:,1:]]-y[t[:,:1]]).swapaxes(1,2)
        def go(ma,lo,hi):
            scale=np.cbrt(6*ma)[:,None,None]
            return np.asarray(certify(A/scale,B/scale,lower=lo,upper=hi)['unresolvedIds'],int)
        return [go(M,1e-8,1e6),go(M,.95,1.05),np.union1d(go(L,-1e6,1.05),go(H,.95,1e6))]
    count=0
    for k,a0 in enumerate(pp['angles'][:-1]):
        base=compute(p[k],p[k+1]); aft=compute(q[k],q[k+1])
        revbase=compute(p[k+1],p[k]); revaft=compute(q[k+1],q[k])
        assert all(np.array_equal(u,v) for u,v in zip(base+aft,revbase+revaft))
        new=[np.setdiff1d(y,x).tolist() for x,y in zip(base,aft)]
        print(json.dumps(dict(angle=float(a0),base=list(map(len,base)),candidate=list(map(len,aft)),newlyFlagged=new,reverseIdentical=True)),flush=True)
        count+=sum(map(len,new))
    print('SWEEP_NEW_FLAGS',count)
    assert count==0


if __name__=='__main__':
    import hashlib
    from pathlib import Path
    output='region-varying-1.npz'
    for k in range(1,8):
        fit(k)
    assemble(output)
    digest=hashlib.sha256(Path(output).read_bytes()).hexdigest()
    print('VARYING_CANDIDATE_SHA256',digest,flush=True)
    assert digest=='1090ffda0bebbed0cf4ddb2c3f518d66fd965a1f4a6bce5a1584d91726131207'
    screen(output)
    print('DIAGNOSTIC_ONLY volumeCertified=false releaseEligible=false',flush=True)
