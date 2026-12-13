"""Non-release transport feasibility on the alternate interior mesh."""
from pathlib import Path
import hashlib,json,numpy as np
from scipy.sparse import coo_matrix,diags,eye,vstack
from scipy.sparse.linalg import lsmr
from linear_volume_band import certify
from volumetric_reference import Solid
from material_pose import boundary_targets
from linear_swept_separation import screen_linear_motion

r=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
out=r/'remesh-90-separation';out.mkdir()
a=r/'material'/'reference-density-envelopes.npz'
manifest=read(a.parent/'material-bounds.json')
assert sha(a)==manifest['archiveSha256']=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
assert manifest['envelopesWithinOriginalGuard']==manifest['totalEnvelopes']
with np.load(a,allow_pickle=False) as z:
    base=z['nodes'];T=z['tets'];faces=z['faces'];c=z['classes']
    volume=z['posedVolume'];m=z['diagnosticBalancedMass'];lo=z['massLower'];hi=z['massUpper']
with np.load(r/'pilot'/'reference'/'cage.npz',allow_pickle=False) as z:
    source=z['nodes'];classes=z['classes'];n=len(z['sourcePoints']);originalFaces=z['sourceFaces']
    scale=float(z['worldUnitsPerMm']);center=z['centerWorld']
assert scale==.00555 and np.array_equal(faces,originalFaces)
fixed=np.flatnonzero(c>=0)
assert np.array_equal(fixed,np.flatnonzero(classes>=0)) and np.all(fixed<n)
exact=r/'rig'/'targets.json';wide=r/'rig-high'/'targets.json'
assert sha(exact)=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
assert sha(wide)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
rig={p['elev']:p for p in read(wide)['poses']}
rig.update({p['elev']:p for p in read(exact)['poses']})
def pins(deg):
    return boundary_targets(source,fixed,classes,rig[deg],center,scale)
assert np.array_equal(base[fixed].astype('f4'),pins(45).astype('f4'))
solid=Solid(base,T,fixed,element_weights=m)
T=solid.tets
assert np.allclose(solid.volumes,volume,rtol=1e-10,atol=1e-10)
free=solid.free
fd=(3*free[:,None]+np.arange(3)).ravel()
xx=3*T[:,:,None]+np.arange(3)
rr=np.broadcast_to(np.arange(len(T))[:,None,None],xx.shape)
grad=np.concatenate((-solid.inverse.sum(1)[:,None,:],solid.inverse),axis=1)
alpha=volume/m; low_alpha=volume/hi; high_alpha=volume/lo
skin=free<n
V=np.clip(np.sqrt(m/np.median(m)),.3,4.0)
guard_lo=.95/low_alpha
guard_hi=1.05/high_alpha
ref_tri=base[faces]
dx=ref_tri[:,1:]-ref_tri[:,:1]
metric=np.linalg.inv(np.linalg.cholesky(dx@dx.transpose(0,2,1)))
def stretches(x):
    t=x[faces]
    G=metric@(t[:,1:]-t[:,:1])
    s=np.linalg.svd(G,compute_uv=False)
    return dict(outside=int(((s[:,0]>4)|(s[:,1]<.25)).sum()),least=float(s[:,1].min()),greatest=float(s[:,0].max()))
F=lambda x:solid.edges(x.astype('f4').astype('f8'))@solid.inverse
def stats(j):
    est=j*alpha
    b=(j<guard_lo)|(j>guard_hi)
    fail=(est<.95)|(est>1.05)
    return dict(estimatedOutside=int(fail.sum()),envelopeOutside=int(b.sum()),inverted=int((j<=0).sum()),
        ratioMin=float(est.min()),ratioMax=float(est.max()),
        badEstimatedMaterialFraction=float(m[fail].sum()/m.sum()),
        badEnvelopeMaterialFraction=float(m[b].sum()/m.sum()))
def cost(j):
    e=j-np.clip(j,guard_lo,guard_hi)
    d=j*alpha-np.clip(j*alpha,.952,1.048)
    return float(np.mean(V*(d*d+.08*e*e))+.006*np.max(np.abs(d))**2)
# Penalize the collapse in the visible triangle explicitly; previously
# the optimizer only noticed it at the hard stop and rejected every step.
sh_cols=(3*faces[:,:,None]+np.arange(3))
def surface_state(z):
    t=z[faces]
    G=metric@(t[:,1:]-t[:,:1])
    U,h,Vh=np.linalg.svd(G,full_matrices=False)
    return U,h,Vh
def surface_objective(h):
    d=np.maximum(.66-h[:,1],0.)
    e=np.maximum(h[:,0]-1.65,0.)
    return float(.002*(np.mean(d*d+e*e))+.012*(d.max()**2+e.max()**2))
def surface_rows(z):
    U,h,Vh=surface_state(z)
    ids_below=np.flatnonzero(h[:,1]<.75)
    ids_above=np.flatnonzero(h[:,0]>1.5)
    f=np.r_[ids_below,ids_above]
    k=np.r_[np.ones(len(ids_below),int),np.zeros(len(ids_above),int)]
    sig=h[f,k]
    target=np.where(k==1,np.maximum(.72,sig),np.minimum(1.55,sig))
    D=U[f,:,k,None]*Vh[f,k,None,:]
    edge_grad=metric[f].transpose(0,2,1)@D
    deriv=np.concatenate((-edge_grad.sum(axis=1,keepdims=True),edge_grad),axis=1)
    weight=.36+1.1*np.clip(np.abs(target-sig),0.,1.)
    rid=np.broadcast_to(np.arange(len(f))[:,None,None],deriv.shape)
    A=coo_matrix(((weight[:,None,None]*deriv).ravel(),(rid.ravel(),sh_cols[f].ravel())),
                  shape=(len(f),z.size)).tocsr()[:,fd]
    return A,weight*(target-sig),h
def merit(j,h):
    miss=j-np.clip(j,guard_lo,guard_hi)
    return cost(j)+float(.40*np.mean(miss[focus]**2)+.045*np.max(np.abs(miss[focus]))**2)+surface_objective(h)
def better(z):
    G=F(z);j=np.linalg.det(G)
    Y=solid.edges(z)@solid.inverse
    co=np.stack([np.cross(Y[:,:,1],Y[:,:,2]),np.cross(Y[:,:,2],Y[:,:,0]),np.cross(Y[:,:,0],Y[:,:,1])],axis=2)
    dd=np.einsum('tik,tjk->tij',grad,co,optimize=True)
    A=coo_matrix((dd.ravel(),(rr.ravel(),xx.ravel())),shape=(len(T),z.size)).tocsr()[:,fd]
    r1=j-np.clip(j,.955/alpha,1.045/alpha)
    r2=j-np.clip(j,guard_lo,guard_hi)
    w=np.sqrt(V)*np.where(np.abs(r1)>0,1.0,.3)
    w[focus]*=4.0
    S,shape_rhs,h0=surface_rows(z)
    reg=np.repeat(np.where(skin,.31,.036),3)
    K=vstack((diags(w)@A,S,diags(reg)),format='csr')
    ans=lsmr(K,np.r_[-w*np.where(focus,r2,.83*r1+.17*r2),shape_rhs,np.zeros(len(fd))],atol=1e-5,btol=1e-5,maxiter=220)[0]
    move=ans.reshape(-1,3)
    cap=np.where(skin,.24,.52)
    proposed=np.linalg.norm(move,axis=1)/cap
    move/=max(1.,float(np.quantile(proposed,.997)))
    move*=np.minimum(1.,2*cap/np.maximum(np.linalg.norm(move,axis=1),1e-20))[:,None]
    old=merit(j,h0)
    pool=[]
    for mix in (1.,.5,.25,.125,.0625,.03125,.015625):
        next=z.copy();next[free]+=mix*move
        jj=np.linalg.det(F(next))
        t=next[faces]
        h=np.linalg.svd(metric@(t[:,1:]-t[:,:1]),compute_uv=False)
        score=merit(jj,h)
        if np.max(np.linalg.norm(next[:n]-initial[:n],axis=1))<=.65 and jj.min()>0 and score<old-1e-12 and np.all((h[:,1]>=.25)&(h[:,0]<=4.)):
            pool.append((score,mix,next))
    return min(pool,key=lambda k:k[:2]) if pool else None


from linear_swept_separation import axes_at,oriented_gaps
from linear_shared_feature import audit_shared_motion
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack
p=r/'prior-90'/'ninety-diagnostic.npz'
prior=read(p.parent/'result.json')
assert prior['usedTargetedMaterialBounds'] and not prior['releaseEligible']
assert prior['final']['distinct']==1 and prior['final']['shared']==2
with np.load(p,allow_pickle=False) as d:
    q=d['nodes'].astype(float)
    assert float(d['angle'])==90 and np.array_equal(d['faces'],faces)
assert np.array_equal(q[fixed],pins(90).astype('f4'))
J0=np.linalg.det(F(q))
crc=screen_linear_motion(q[:n],q[:n],faces,max_depth=0)
sh=audit_shared_motion(q[:n],q[:n],faces)
issues=[v['pair'] for g in sh['groups'] for v in g['unresolved']]
pair=crc['unresolved'][0]['pair']
assert pair==prior['final']['pairs'][0]['pair']==[41314,41329] and len(issues)==2
core=np.unique(faces[np.unique(np.r_[pair,np.asarray(issues).ravel()])])
for _ in range(3):
    core=np.unique(T[np.isin(T,core).any(1)])
support=np.intersect1d(free,core)
local=np.flatnonzero(np.isin(T,support).any(1))
xyz=(3*support[:,None]+np.arange(3)).ravel()
N=len(xyz)
A,B=faces[pair]
def derivative(x):
    X=solid.edges(x)@solid.inverse
    C=np.stack([np.cross(X[:,:,1],X[:,:,2]),np.cross(X[:,:,2],X[:,:,0]),np.cross(X[:,:,0],X[:,:,1])],axis=2)
    G=np.einsum('tik,tjk->tij',grad,C,optimize=True)
    return coo_matrix((G.ravel(),(rr.ravel(),xx.ravel())),shape=(len(T),x.size)).tocsr()[local][:,xyz]
def constraint(axis):
    a=np.zeros((9,q.size))
    for k,(u,v) in enumerate((u,v) for u in A for v in B):
        a[k,3*v:3*v+3]=axis
        a[k,3*u:3*u+3]=-axis
    return a
ax,val=axes_at(q[A][None],q[B][None]);dl,dr=oriented_gaps(q[A][None],q[B][None],ax)
dirs=np.r_[ax[0],-ax[0]];dg=np.r_[dl[0],dr[0]]
ok=np.tile(val[0],2)
take=[i for i in np.argsort(-np.where(ok,dg,-np.inf)) if ok[i]][:6]
lo=np.minimum(J0,.95/alpha)
hi=np.maximum(J0,1.05/alpha)
base_error=float(cost(J0))
start=stretches(q)
trace=[]
for idx in take:
    raw=constraint(dirs[idx])
    S=csr_matrix(raw[:,xyz])
    x=q.copy()
    for j in range(3):
        now=np.linalg.det(F(x))
        M=vstack([derivative(x),S],format='csr')
        want=.001 if j==0 else .0015
        lower=np.r_[lo[local]-now[local],np.full(9,want)-raw@x.ravel()]
        upper=hi[local]-now[local]
        c=csr_matrix(-np.ones((M.shape[0],1)));zero=csr_matrix((M.shape[0],1))
        I=eye(N,format='csr');zeroN=csr_matrix((N,1));rad=csr_matrix(-np.ones((N,1)))
        K=vstack([hstack([M[:-9],c[:-9],zero[:-9]]),hstack([-M,c,zero]),
                  hstack([I,zeroN,rad]),hstack([-I,zeroN,rad])],format='csr')
        opt=linprog(np.r_[np.zeros(N),1000.,1.],A_ub=K,b_ub=np.r_[upper,-lower,np.zeros(2*N)],
            bounds=[(-.04,.04)]*N+[(0,None),(0,.04)],method='highs',options={'time_limit':30})
        row=dict(axis=int(idx),initialGapMm=float(dg[idx]),iteration=j,solverStatus=int(opt.status),freeNodes=len(support))
        trace.append(row)
        if not opt.success:break
        x[support]+=opt.x[:N].reshape(-1,3)
        x=x.astype('f4').astype(float)
        assert np.array_equal(q[fixed],x[fixed])
        vals=np.linalg.det(F(x)); state=stretches(x)
        gap=float((raw@x.ravel()).min())
        row.update(gapMm=gap,error=cost(vals),lambdaSlack=float(opt.x[-2]),
            movedMaxMm=float(np.linalg.norm(x[:n]-q[:n],axis=1).max()),
            estimatedOutside=stats(vals)['estimatedOutside'],shape=state,inverted=int((vals<=0).sum()))
        if gap<=0 or state['outside'] or np.any(vals<=0) or row['error']>base_error*1.0001:
            continue
        ds=screen_linear_motion(x[:n],x[:n],faces,max_depth=0)
        cs=audit_shared_motion(x[:n],x[:n],faces)
        row.update(distinct=ds['unresolvedCount'],shared=sum(r['unresolvedCount'] for r in cs['groups']))
        print('NINETY_SEPARATION_TEST '+json.dumps(row,allow_nan=False),flush=True)
        if row['distinct']==row['shared']==0:
            f=out/'ninety-shape-only.npz'
            np.savez_compressed(f,nodes=x.astype('f4'),faces=faces,angle=90.)
            outcome=dict(acceptedForStaticSeparation=True,archiveSha256=sha(f),sourceSha256=sha(p),rows=trace,
                         motionCertified=False,volumeCertified=False,releaseEligible=False)
            (out/'separation.json').write_text(json.dumps(outcome,allow_nan=False,indent=2)+'\n')
            print('NINETY_SEPARATION_ACCEPT '+sha(f),flush=True)
            raise SystemExit(0)
outcome=dict(acceptedForStaticSeparation=False,sourceSha256=sha(p),rows=trace,
             motionCertified=False,volumeCertified=False,releaseEligible=False)
(out/'separation.json').write_text(json.dumps(outcome,allow_nan=False,indent=2)+'\n')
print('NINETY_SEPARATION_REJECT '+json.dumps(outcome,allow_nan=False),flush=True)
