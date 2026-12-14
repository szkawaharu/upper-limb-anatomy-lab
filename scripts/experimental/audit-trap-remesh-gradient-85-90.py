"""Non-release transport feasibility on the alternate interior mesh."""
from pathlib import Path
import hashlib,json,numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix,diags,eye,vstack
from scipy.sparse.linalg import lsmr
from linear_volume_band import certify
from volumetric_reference import Solid
from material_pose import boundary_targets
from linear_swept_separation import screen_linear_motion

r=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
out=r/'gradient-85-90';out.mkdir()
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
def fit_gradient(z0,neighbor):
    nfree=len(free)
    bounds_physical=np.repeat(np.where(skin,.16,.40),3)
    bridge=np.zeros(len(base),bool);bridge[free]=True
    reg=np.where(skin,.00018,.000018)
    fd_ids=free.astype(int)
    def cofactor(B):
        return np.stack([np.cross(B[:,:,1],B[:,:,2]),np.cross(B[:,:,2],B[:,:,0]),np.cross(B[:,:,0],B[:,:,1])],axis=2)
    def dJ(B):
        return np.einsum('tik,tjk->tij',grad,cofactor(B),optimize=True)
    j_der=dJ(solid.edges(z0)@solid.inverse)
    mag=np.zeros(len(base))
    np.add.at(mag,T.ravel(),np.sum(j_der*j_der,axis=2).ravel())
    normal=np.sqrt(mag[free])
    hx=np.clip((np.median(normal)/np.maximum(normal,1e-7))**.24,.25,3.)
    def pack(d):
        v=z0.copy()
        v[fd_ids]+=d.reshape(nfree,3)*hx[:,None]
        return v
    def objective(d):
        v=pack(d)
        D=solid.edges(v)@solid.inverse
        J=np.linalg.det(D)
        est=J*alpha
        e=est-np.clip(est,.96,1.04)
        r=J-np.clip(J,guard_lo,guard_hi)
        inv=np.minimum(J-.34,0.)
        score=float(np.mean(V*(e*e+.075*r*r+18*inv*inv)))
        coeff=2*V*(e*alpha+.075*r+18*inv)/len(T)
        G=np.zeros_like(v)
        np.add.at(G,T.ravel(),(coeff[:,None,None]*dJ(D)).reshape(-1,3))
        U,h,W=surface_state(v)
        shape_err=np.column_stack((np.maximum(h[:,0]-1.7,0.),np.minimum(h[:,1]-.62,0.)))
        shape_weight=.018/len(faces)
        score+=float(shape_weight*np.sum(shape_err**2))
        idx,k=np.nonzero(shape_err)
        if len(idx):
            dd=2*shape_weight*shape_err[idx,k]
            dh=U[idx,:,k,None]*W[idx,k,None,:]*dd[:,None,None]
            ed=metric[idx].transpose(0,2,1)@dh
            q=np.concatenate((-ed.sum(1,keepdims=True),ed),axis=1)
            np.add.at(G,faces[idx].ravel(),q.reshape(-1,3))
        o=v[free]-neighbor[free]
        score+=float(np.sum(reg[:,None]*o*o)/nfree)
        gf=G[free]+2*reg[:,None]*o/nfree
        return score,(gf*hx[:,None]).ravel()
    z=np.zeros(nfree*3)
    f,g=objective(z)
    # The active hinge sets can change across a broad finite-difference
    # step. Confirm the same analytical directional derivative on a
    # converging submicrometre scale, retaining the original error limit.
    discrepancies=[]
    for phase in (.5,1.4):
        d=np.sin(np.arange(z.size)+phase)
        analytic=float(g@d)
        probes=[]
        for eps in (1e-6,2e-7,5e-8):
            finite=(objective(z+eps*d)[0]-objective(z-eps*d)[0])/(2*eps)
            probes.append(float(finite))
        print('GRADIENT_PROBE '+json.dumps(dict(phase=phase,analytic=analytic,central=probes)),flush=True)
        np.testing.assert_allclose(probes[-2:],analytic,rtol=1e-3,atol=1e-7)
        discrepancies.append(max(abs(p-analytic) for p in probes[-2:]))
    cap=bounds_physical/np.repeat(hx,3)
    res=minimize(objective,z,jac=True,method='L-BFGS-B',bounds=np.c_[-cap,cap],
                 options=dict(maxiter=48,maxls=24,ftol=3e-12,gtol=3e-9,maxcor=7))
    candidate=pack(res.x)
    return candidate,dict(initial=float(f),final=float(res.fun),iterations=int(res.nit),
                          status=int(res.status),directionalProbeError=max(discrepancies))

from linear_shared_feature import audit_shared_motion
track=r/'path'/'remesh-diagnostic-poses.npz'
assert read(track.parent/'remesh-motion.json')['sourceSha256']==sha(a)
with np.load(track,allow_pickle=False) as p:
    assert p['angles'][-2:].tolist()==[87.5,90.] and np.array_equal(p['faces'],faces)
    [m85]=np.flatnonzero(p['angles']==85.)
    begin=p['nodes'][m85].astype(float)
    bridge=p['nodes'][-2].astype(float)
src=r/'protected'/'protected-0.35.npz'
assert sha(src)=='9727c41a648cdebd848904a69b3df70799d5da90187f8bac6f5aa722488c838b'
with np.load(src,allow_pickle=False) as p:
    assert float(p['angle'])==90 and np.array_equal(p['faces'],faces)
    last=p['nodes'].astype(float)
angles=np.arange(85.,90.01,.5).tolist()
prior_dir=r/'prior-warm'
prior=read(prior_dir/'passage.json')
assert prior['angles']==np.linspace(87.5,90,6).tolist() and prior['sourceNinetySha256']==sha(src)
warm_archive=prior_dir/'diagnostic-passage.npz'
with np.load(warm_archive,allow_pickle=False) as p:
    warm={float(d):x.astype(float) for d,x in zip(p['angles'],p['nodes'])}
    assert np.array_equal(p['faces'],faces) and np.array_equal(warm[87.5],bridge) and np.array_equal(warm[90.],last)
def interpolate(angle):
    if angle<=87.5:return begin+(angle-85.)/2.5*(bridge-begin)
    return bridge+(angle-87.5)/2.5*(last-bridge)
assert np.array_equal(begin[fixed],pins(angles[0]).astype('f4')) and np.array_equal(last[fixed],pins(angles[-1]).astype('f4'))
controls=np.stack([interpolate(d) for d in angles])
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
    canReuse=angle in warm
    init=warm[angle].copy() if canReuse else controls[i].copy()
    assert np.array_equal(init[fixed].astype('f4'),pins(angle).astype('f4'))
    init[fixed]=pins(angle)
    blended=.5*keys[i-1]+.5*warm.get(angles[i+1],controls[i+1])
    prior=solid.predict_boundary(blended,pins(angle))
    x,fitinfo=fit_gradient(init,prior)
    qj=np.linalg.det(F(x));qd=stretches(x)
    accepted=bool(qj.min()>0 and qd['outside']==0 and fitinfo['final']<fitinfo['initial'])
    if not accepted:x=init
    assert np.array_equal(x[fixed],pins(angle))
    keys[i]=x
    row=dict(angle=angle,usedPriorWarmStart=canReuse,baseline=stats(np.linalg.det(F(controls[i]))),before=stats(np.linalg.det(F(init))),after=stats(np.linalg.det(F(x))),fit=fitinfo,keptForSweep=accepted,
           shape=stretches(x),maxMovementMm=float(np.linalg.norm(x[:n]-init[:n],axis=1).max()))
    reports.append(row)
    print('PASSAGE_SHAPE '+json.dumps(row,allow_nan=False),flush=True)
fit=[segment(x,y) for x,y in zip(keys[:-1],keys[1:])]
comparison=dict(angles=angles,linear=linear,fit=fit,poseReports=reports,sourceNinetySha256=sha(src),warmSourceSha256=sha(warm_archive),
                contactMotionChecked=False,releaseEligible=False)
(out/'passage.json').write_text(json.dumps(comparison,allow_nan=False,indent=2)+'\n')
print('PASSAGE_FIT '+json.dumps(fit),flush=True)
np.savez_compressed(out/'diagnostic-passage.npz',nodes=keys.astype('f4'),angles=angles,faces=faces)
