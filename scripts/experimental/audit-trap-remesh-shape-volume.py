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
out=r/'remesh-shape-volume';out.mkdir()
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
def better(z):
    G=F(z);j=np.linalg.det(G)
    Y=solid.edges(z)@solid.inverse
    co=np.stack([np.cross(Y[:,:,1],Y[:,:,2]),np.cross(Y[:,:,2],Y[:,:,0]),np.cross(Y[:,:,0],Y[:,:,1])],axis=2)
    dd=np.einsum('tik,tjk->tij',grad,co,optimize=True)
    A=coo_matrix((dd.ravel(),(rr.ravel(),xx.ravel())),shape=(len(T),z.size)).tocsr()[:,fd]
    r1=j-np.clip(j,.955/alpha,1.045/alpha)
    r2=j-np.clip(j,guard_lo,guard_hi)
    w=np.sqrt(V)*np.where(np.abs(r1)>0,1.0,.3)
    S,shape_rhs,h0=surface_rows(z)
    reg=np.repeat(np.where(skin,.23,.045),3)
    K=vstack((diags(w)@A,S,diags(reg)),format='csr')
    ans=lsmr(K,np.r_[-w*(.83*r1+.17*r2),shape_rhs,np.zeros(len(fd))],atol=1e-5,btol=1e-5,maxiter=220)[0]
    move=ans.reshape(-1,3)
    cap=np.where(skin,.18,.44)
    move*=np.minimum(1.,cap/np.maximum(np.linalg.norm(move,axis=1),1e-20))[:,None]
    old=cost(j)+surface_objective(h0)
    pool=[]
    for mix in (1.,.5,.25,.125):
        next=z.copy();next[free]+=mix*move
        jj=np.linalg.det(F(next))
        t=next[faces]
        h=np.linalg.svd(metric@(t[:,1:]-t[:,:1]),compute_uv=False)
        score=cost(jj)+surface_objective(h)
        if jj.min()>0 and score<old-1e-12 and np.all((h[:,1]>=.25)&(h[:,0]<=4.)):
            pool.append((score,mix,next))
    return min(pool,key=lambda k:k[:2]) if pool else None
rows=[];paths=[base.astype('f4')];degrees=[45.]
p=base.copy()
seam=np.linalg.det(F(p))
print('REMESH_SEAM '+json.dumps(stats(seam)),flush=True)
for angle in [*np.arange(46,61,dtype=float),*np.arange(62.5,90.01,2.5)]:
    target=pins(angle)
    seed=solid.predict_boundary(p,target)
    first=np.linalg.det(F(seed))
    if first.min()<=0:
        print('REMESH_STOP '+json.dumps(dict(angle=angle,reason='boundary predictor inversion',at=float(first.min()))),flush=True)
        break
    z=seed.copy();history=[]
    for i in range(13):
        solved=better(z)
        if solved is None:break
        merit,mix,z=solved
        history.append([merit,mix])
    assert np.array_equal(z[fixed],target)
    Q,K=F(p),F(z)
    estimated=alpha[:,None,None]**(1/3)
    proof=certify(Q*estimated,K*estimated)
    row=dict(angle=angle,before=stats(first),after=stats(np.linalg.det(K)),
        estimatedSweptOutside=proof['unresolvedCount'],steps=history,outerShape=stretches(z),
        releaseEligible=False,motionCertified=False)
    if angle in (50.,55.,60.,70.,80.,90.):
        lower=low_alpha[:,None,None]**(1/3)
        upper=high_alpha[:,None,None]**(1/3)
        low_check=certify(Q*lower,K*lower,lower=.95,upper=1e5)
        high_check=certify(Q*upper,K*upper,lower=1e-10,upper=1.05)
        row['envelopeSweptOutside']=len(set(low_check['unresolvedIds'])|set(high_check['unresolvedIds']))
        row['staticNonAdjacentUnresolved']=screen_linear_motion(z[:n],z[:n],faces,max_depth=0)['unresolvedCount']
    rows.append(row);degrees.append(float(angle));paths.append(z.astype('f4'))
    (out/'remesh-motion.json').write_text(json.dumps(dict(rows=rows,sourceSha256=sha(a),diagnostic=True,releaseEligible=False),indent=2,allow_nan=False)+'\n')
    print('REMESH_TRANSPORT '+json.dumps(row,allow_nan=False),flush=True)
    p=z
    if len(rows)>3 and all(x['after']['inverted'] or (not x['steps'] and x['after']['estimatedOutside']>1000) for x in rows[-3:]):
        print('REMESH_STOP '+json.dumps(dict(angle=angle,reason='three stalled constrained poses')),flush=True)
        break
np.savez_compressed(out/'remesh-diagnostic-poses.npz',nodes=np.stack(paths),angles=degrees,faces=faces)
