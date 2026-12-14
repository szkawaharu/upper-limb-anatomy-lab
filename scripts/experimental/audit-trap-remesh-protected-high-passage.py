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
out=r/'protected-high-passage';out.mkdir()
a=r/'mass'/'reference-density-envelopes.npz'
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
wide=r/'rig'/'targets.json'
assert sha(wide)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
rig={p['elev']:p for p in read(wide)['poses']}
def pins(deg):
    return boundary_targets(source,fixed,classes,rig[deg],center,scale)
assert np.array_equal(base[fixed].astype('f4'),pins(45).astype('f4'))
solid=Solid(base,T,fixed,element_weights=m)
T=solid.tets
assert np.allclose(solid.volumes,volume,rtol=1e-10,atol=1e-10)
# Freeze the vertices of the formerly overlapping triangles and their
# immediate surface fan; a volume update cannot reopen that seam.
ring=np.unique(faces[[41314,41329]])
protected=np.unique(faces[np.isin(faces,ring).any(1)])
free=np.setdiff1d(solid.free,protected)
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
    return cost(j)+float(.13*np.mean(V*miss**2))+surface_objective(h)
def better(z,initial,regularizer):
    G=F(z);j=np.linalg.det(G)
    Y=solid.edges(z)@solid.inverse
    co=np.stack([np.cross(Y[:,:,1],Y[:,:,2]),np.cross(Y[:,:,2],Y[:,:,0]),np.cross(Y[:,:,0],Y[:,:,1])],axis=2)
    dd=np.einsum('tik,tjk->tij',grad,co,optimize=True)
    A=coo_matrix((dd.ravel(),(rr.ravel(),xx.ravel())),shape=(len(T),z.size)).tocsr()[:,fd]
    r1=j-np.clip(j,.955/alpha,1.045/alpha)
    r2=j-np.clip(j,guard_lo,guard_hi)
    w=np.sqrt(V)*np.where(np.abs(r1)>0,1.0,.3)
    gnorm=np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel())
    w*=np.clip((np.maximum(gnorm,1e-6)/np.median(gnorm[gnorm>0]))**(-1/3),.30,3.)
    w*=1.+np.minimum(2.,2.5*np.abs(r2))

    S,shape_rhs,h0=surface_rows(z)
    reg=np.repeat(np.where(skin,.31,.036),3)
    K=vstack((diags(w)@A,S,diags(reg)),format='csr')
    ans=lsmr(K,np.r_[-w*(.72*r1+.28*r2),shape_rhs,(reg.reshape(-1,3)*(regularizer[free]-z[free])).ravel()],atol=1e-5,btol=1e-5,maxiter=220)[0]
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

from linear_shared_feature import audit_shared_motion
track=r/'path'/'remesh-diagnostic-poses.npz'
assert read(track.parent/'remesh-motion.json')['sourceSha256']==sha(a)
with np.load(track,allow_pickle=False) as p:
    assert p['angles'][-2:].tolist()==[87.5,90.] and np.array_equal(p['faces'],faces)
    begin=p['nodes'][-2].astype(float)
src=r/'protected'/'protected-0.35.npz'
assert sha(src)=='9727c41a648cdebd848904a69b3df70799d5da90187f8bac6f5aa722488c838b'
with np.load(src,allow_pickle=False) as p:
    assert float(p['angle'])==90 and np.array_equal(p['faces'],faces)
    last=p['nodes'].astype(float)
angles=np.linspace(87.5,90,6).tolist()
assert np.array_equal(begin[fixed],pins(angles[0]).astype('f4')) and np.array_equal(last[fixed],pins(angles[-1]).astype('f4'))
controls=np.stack([begin+(i/5)*(last-begin) for i in range(6)])
for i,d in enumerate(angles[1:-1],1):
    controls[i]=solid.predict_boundary(controls[i],pins(d))
def segment(x,y):
    X=F(x)*alpha[:,None,None]**(1/3)
    Y=F(y)*alpha[:,None,None]**(1/3)
    js,je=[np.linalg.det(f) for f in [X,Y]]
    v=certify(X,Y)
    a,b=(x[:n].astype('f4').astype(float),y[:n].astype('f4').astype(float))
    d=screen_linear_motion(a,b,faces)
    h=audit_shared_motion(a,b,faces)
    bad=set(v['unresolvedIds'])
    endpoints=set(np.flatnonzero((js<.95)|(js>1.05)|(je<.95)|(je>1.05)).tolist())
    return dict(estimatedSweptOutside=len(bad),estimatedEndpointOutside=len(endpoints),
           extraSweptOutside=len(bad-endpoints),distinct=d['unresolvedCount'],
           shared=sum(r['unresolvedCount'] for r in h['groups']))
linear=[segment(a,b) for a,b in zip(controls[:-1],controls[1:])]
print('PASSAGE_LINEAR '+json.dumps(linear),flush=True)
keys=controls.copy()
reports=[]
for i,angle in enumerate(angles[1:-1],1):
    init=controls[i]
    blended=.5*keys[i-1]+.5*controls[i+1]
    prior=solid.predict_boundary(blended,pins(angle))
    x=init.copy()
    steps=[]
    for k in range(14):
        nxt=better(x,init,prior)
        if nxt is None:break
        m,f,x=nxt
        steps.append([m,f])
    assert np.array_equal(x[fixed],pins(angle))
    keys[i]=x
    row=dict(angle=angle,before=stats(np.linalg.det(F(init))),after=stats(np.linalg.det(F(x))),steps=steps,
           shape=stretches(x),maxMovementMm=float(np.linalg.norm(x[:n]-init[:n],axis=1).max()))
    reports.append(row)
    print('PASSAGE_SHAPE '+json.dumps(row,allow_nan=False),flush=True)
fit=[segment(x,y) for x,y in zip(keys[:-1],keys[1:])]
comparison=dict(angles=angles,linear=linear,fit=fit,poseReports=reports,sourceNinetySha256=sha(src),
                contactMotionChecked=False,releaseEligible=False)
(out/'passage.json').write_text(json.dumps(comparison,allow_nan=False,indent=2)+'\n')
print('PASSAGE_FIT '+json.dumps(fit),flush=True)
np.savez_compressed(out/'diagnostic-passage.npz',nodes=keys.astype('f4'),angles=angles,faces=faces)
