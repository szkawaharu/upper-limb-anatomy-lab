"""Diagnostic A/B: coupled volume and deviatoric shape correction from pinned 45 degrees."""
import hashlib, json, os, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation
from scipy.sparse import eye, hstack, vstack, csr_matrix
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import lsmr
from volumetric_reference import Solid
from material_pose import boundary_targets,material_to_bone
from sparse_volume_blocks import repair_blocks
from repair_sweep_endpoint import repair_sweep_endpoint
from coupled_tet_frontier import repair_coupled_volume
from volumetric_preconditioner import coupled_boundary_predictor
from linear_volume_band import certify, controls
from linear_swept_separation import screen_linear_motion, axes_at
from linear_shared_feature import audit_shared_motion
from actual_bone_contact import ActualBoneContact,atlas_bones

items=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
fixture=items/'pilot/reference'
c=np.load(fixture/'cage.npz',allow_pickle=False)
s=np.load(fixture/'conforming.npz',allow_pickle=False)
rest=c['nodes']; faces=c['sourceFaces']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
scale=float(c['worldUnitsPerMm']); center=c['centerWorld']; n=len(c['sourcePoints'])
assert scale==.00555 and n==23187 and len(faces)==46402 and np.array_equal(rest[:n],s['points'])
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)

root=items/'wide-rig'
gridfile=root/'targets.json'
grid_sha=sha(gridfile)
assert grid_sha=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
grid=read(gridfile); ps=grid['poses'][:89]
assert grid['worldUnitsPerMm']==scale and [q['elev'] for q in ps]==[45+i/8 for i in range(89)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    a=read(root/f'rig-bound-{label}.json')
    assert a['bone']==label and a['gridSha256']==grid_sha
    assert all(a['poses'][str(i)]==pose[key] for i,pose in enumerate(ps))
    reserve[key]=[round(float(np.ceil(z['pointBoundMm']*1000)/1000),3) for z in a['rows'][:88]]
    assert len(reserve[key])==88 and max(reserve[key])<=.001



from scipy.spatial import cKDTree
from scipy.sparse.linalg import spsolve
area=items/'regional-transport';area.mkdir(exist_ok=True)
src=items/'previous/45-56-isochoric-strain.npz'
# The Actions digest checked by the workflow belongs to the ZIP, not its payload.
input_manifest=read(src.parent/'wide-study.json')
assert input_manifest['file']==src.name and input_manifest['lastDegree']==53.625
assert input_manifest['gridSha256']==grid_sha and sha(src)==input_manifest['sha256']
with np.load(src,allow_pickle=False) as f:
    assert f['angles'][0]==45 and np.array_equal(f['faces'],faces)
    base=f['nodes'][0].astype('f8')
wide=items/'wide-ninety/targets.json'
assert sha(wide)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
frames={p['elev']:p for p in read(wide)['poses']}
p0=ps[0]
assert np.unique(classes[fixed]).tolist()==[0,1]
p0fixed=boundary_targets(rest,fixed,classes,p0,center,scale)
# Same checked reference tolerance as the inherited independent solver.
# Keep the saved 45-degree seam byte-for-byte in the exported fixture.
seed_error=float(np.linalg.norm(base[fixed]-p0fixed,axis=1).max())
print('REGIONAL_INHERITED_PIN_ERROR_MM '+str(seed_error),flush=True)
assert seed_error<1e-8,seed_error
pins0=fixed[classes[fixed]==0];pins1=fixed[classes[fixed]==1]
free=np.flatnonzero(classes<0)
T=solid.tets
edges=np.unique(np.sort(np.concatenate([T[:,[i,j]] for i in range(4) for j in range(i+1,4)]),axis=1),axis=0)
metric=np.maximum(np.linalg.norm(rest[edges[:,0]]-rest[edges[:,1]],axis=1),.1)
ii,jj=edges.T; g=1./metric
W=coo_matrix((np.r_[g,g],(np.r_[ii,jj],np.r_[jj,ii])),shape=(len(rest),len(rest))).tocsr()
L=diags(np.asarray(W.sum(axis=1)).ravel())-W
d0=cKDTree(rest[pins0]).query(rest)[0];d1=cKDTree(rest[pins1]).query(rest)[0]
assert np.min(d0+d1)>0.
ratio=d0/(d0+d1)
smooth=ratio**2/(ratio**2+(1.-ratio)**2)
weights={'distanceSmooth':smooth}
# Solve each connected region with real Dirichlet constraints. An unused
# control vertex or disconnected unpinned island would make a global
# Laplacian singular; isolate it without changing the certified input.
from scipy.sparse.csgraph import connected_components
n_components,labels=connected_components(W,directed=False)
population=np.bincount(labels,minlength=n_components)
c0count=np.bincount(labels[pins0],minlength=n_components)
c1count=np.bincount(labels[pins1],minlength=n_components)
kinds=np.zeros(n_components,dtype=int)
kinds[c0count>0]+=1;kinds[c1count>0]+=2
mixed=free[kinds[labels[free]]==3]
harmonic=smooth.copy()
harmonic[kinds[labels]==1]=0.
harmonic[kinds[labels]==2]=1.
if len(mixed):
    harmonic[mixed]=spsolve(L[mixed][:,mixed],-np.asarray(L[mixed][:,pins1].sum(1)).ravel())
unanchored=np.flatnonzero(kinds[labels]==0)
used=np.unique(T)
unanchored_active=np.intersect1d(unanchored,used)
finite=bool(np.isfinite(harmonic).all())
lo=float(harmonic.min()) if finite else None
hi=float(harmonic.max()) if finite else None
usable=finite and lo>=-1e-9 and hi<=1+1e-9 and not len(unanchored_active)
print('REGIONAL_GRAPH '+json.dumps(dict(components=n_components,unanchoredNodes=len(unanchored),
      unanchoredNodesInMaterial=len(unanchored_active),largest=int(population.max()),mixedFree=len(mixed),
      finite=finite,minWeight=lo,maxWeight=hi,harmonicAcceptedForComparison=usable)),flush=True)
if usable: weights['harmonic']=harmonic.clip(0,1)
for key,w in weights.items():
    assert (w[pins0]==0).all() and (w[pins1]==1).all(),key
R0,t0=material_to_bone(p0,'b',center,scale)
anchor=base[pins1].mean(axis=0)
F=lambda z:solid.edges(z.astype('f4').astype('f8'))@solid.inverse
tri=base[faces]
u=tri[:,1]-tri[:,0];v=tri[:,2]-tri[:,0]
a=np.linalg.norm(u,axis=1);b=np.sum(u*v,axis=1)/a
c0=np.linalg.norm(v-b[:,None]*u/a[:,None],axis=1)
assert a.min()>0 and c0.min()>0
def shape_metrics(z):
    fl=F(z);j=np.linalg.det(fl)
    t=z[faces];du=(t[:,1]-t[:,0])/a[:,None];dv=(t[:,2]-t[:,0]-b[:,None]*du)/c0[:,None]
    sv=np.linalg.svd(np.stack([du,dv],axis=2),compute_uv=False)
    o=(j<.95)|(j>1.05)
    return dict(inverted=int((j<=0).sum()),volumeOutside=int(o.sum()),minJ=float(j.min()),maxJ=float(j.max()),
        surfaceOutside=int(((sv[:,1]<.25)|(sv[:,0]>4)).sum()),
        minSurfaceStretch=float(sv[:,1].min()),maxSurfaceStretch=float(sv[:,0].max()))


out=area/'regional-volume-flux.json'
xyz=T[:,:,None]*3+np.arange(3)
row=np.broadcast_to(np.arange(len(T))[:,None,None],xyz.shape)
grad=np.concatenate((-solid.inverse.sum(1)[:,None,:],solid.inverse),axis=1)
free_dofs=(free[:,None]*3+np.arange(3)).ravel()
rest_conditions=np.linalg.cond(solid.edges(rest))
centroids=rest[T].mean(axis=1)
dist_to_pin=cKDTree(rest[fixed]).query(centroids)[0]
pin_count=np.isin(T,fixed).sum(axis=1)
surface_touch=(T<n).any(axis=1)
def profile(j):
    worst=np.argsort(j)[:20]
    fail=(j<.95)|(j>1.05)
    sets={'inside':~surface_touch,'surface':surface_touch,'onPins':pin_count>0,
          'nearPinNoSharedNodes':(pin_count==0)&(dist_to_pin<5.),'farPin':dist_to_pin>=5.}
    group={k:dict(total=int(m.sum()),out=int((m&fail).sum()),nearCollapse=int((m&(j<.25)).sum())) for k,m in sets.items()}
    return dict(groups=group,worst=[dict(i=int(i),J=float(j[i]),nodes=T[i].tolist(),pinCount=int(pin_count[i]),
        condition=float(rest_conditions[i]),sourceCenter=centroids[i].tolist(),nearestPinMm=float(dist_to_pin[i])) for i in worst])
# Span the broad deformation with a coarse pressure/volume component
# rather than relying on per-element residuals alone. Cell J acceptance
# is unchanged and remains independent of the preconditioner.
weights_vol=np.abs(np.linalg.det(solid.edges(rest)))/6.
assert np.isfinite(weights_vol).all() and weights_vol.min()>0
bins=np.floor((centroids-centroids.min(axis=0))/12.).astype(int)
_,label=np.unique(bins,axis=0,return_inverse=True)
counts=np.bincount(label)
totals=np.bincount(label,weights=weights_vol)
coeff=weights_vol/totals[label]*np.sqrt(counts[label])
P=coo_matrix((coeff,(label,np.arange(len(T)))),shape=(len(counts),len(T))).tocsr()
coarse_target=P@np.ones(len(T))
def flux(j):
    local=P@j/np.sqrt(counts)
    return dict(mean=float(weights_vol@j/weights_vol.sum()),regionCount=len(counts),
         minRegion=float(local.min()),maxRegion=float(local.max()),
         rmsRegion=float(np.linalg.norm(local-1.)/np.sqrt(len(local))))
def merit(j):
    err=np.maximum(np.abs(j-1.)-.044,0.)
    return float(np.linalg.norm(err)+3.*err.max()+.55*np.linalg.norm(P@j-coarse_target))
def project(z,clamp):
    # Apply local volume correction incrementally at the new prescribed
    # pins; never use a flipped predictor as an initial condition.
    first=z.copy()
    for k in range(8):
        D=F(z);J=np.linalg.det(D)
        if J.min()<=0 or not ((J<.95)|(J>1.05)).any():break
        M=np.stack((np.cross(D[:,:,1],D[:,:,2]),np.cross(D[:,:,2],D[:,:,0]),np.cross(D[:,:,0],D[:,:,1])),axis=2)
        jac=grad@M.transpose(0,2,1)
        d=np.where(np.abs(J-1.)>.044,1.,.35)*np.where(J<.65,1.+3.*(.65-J),1.)
        Dv=coo_matrix((jac.ravel(),(row.ravel(),xyz.ravel())),shape=(len(J),z.size)).tocsr()[:,free_dofs]
        B=diags(d)@Dv
        reg=np.repeat(np.where(free<n,1.3,.25),3)
        system=vstack((B,.85*(P@Dv),diags(reg)),format='csr')
        error=np.r_[d*(np.clip(J,.968,1.032)-J),.85*(coarse_target-P@J),np.zeros(len(reg))]
        s=lsmr(system,error,atol=2e-5,btol=2e-5,maxiter=160)[0].reshape(-1,3)
        norms=np.linalg.norm(s,axis=1)
        if not np.isfinite(norms).all():break
        s*=np.minimum(1.,.04/np.maximum(norms,1e-20))[:,None]
        accepted=[]
        for rate in (1.,.5,.25,.125):
            y=z.copy();y[free]+=rate*s
            if np.linalg.norm(y[:n]-first[:n],axis=1).max()>clamp:continue
            test=np.linalg.det(F(y))
            if test.min()<max(1e-8,.90*J.min()) or merit(test)>=merit(J):continue
            accepted.append((merit(test),-rate,y))
        if not accepted:break
        _,_,z=min(accepted,key=lambda q:q[:2])
    assert np.array_equal(z[fixed],first[fixed])
    return z


# Distortion is measured relative to the verified start, not to an
# identity pose that would erase the already accepted 45-degree shape.
inv_start=np.linalg.inv(F(base))
basis=np.array([
    [[1,-0.,0],[0,-1,0],[0,0,0]],
    [[1,0,0],[0,1,0],[0,0,-2]],
    [[0,1,0],[1,0,0],[0,0,0]],
    [[0,0,1],[0,0,0],[1,0,0]],
    [[0,0,0],[0,0,1],[0,1,0]],
],dtype=float)
basis/=np.sqrt((basis**2).sum((1,2)))[:,None,None]
shape_row=np.broadcast_to(np.arange(len(T)*5).reshape(-1,5,1,1),(len(T),5,4,3)).ravel()
shape_col=np.broadcast_to(xyz[:,None,:,:],(len(T),5,4,3)).ravel()
def shape_log(D):
    # Spatial Hencky strain, dropping its isotropic (volume) component.
    U,s,_=np.linalg.svd(D@inv_start)
    return np.einsum('tik,tk,tjk,hij->th',U,np.log(np.maximum(s,1e-12)),U,basis,optimize=True)
def joint_merit(D):
    J=np.linalg.det(D)
    m=merit(J)
    H=shape_log(D)
    return m+.18*np.linalg.norm(H[surface_touch])+.08*np.linalg.norm(H[~surface_touch])
def coupled(z,clamp):
    first=z.copy()
    for _ in range(8):
        D=F(z);J=np.linalg.det(D)
        if J.min()<=0:break
        G=grad@np.linalg.inv(D)
        A=coo_matrix((G.ravel(),(row.ravel(),xyz.ravel())),shape=(len(T),z.size)).tocsr()[:,free_dofs]
        AV=diags(J)@A
        H=shape_log(D)
        d=np.where(np.abs(J-1.)>.044,1.,.35)*np.where(J<.65,1.+3.*(.65-J),1.)
        sh=np.where(surface_touch,.38,.19)
        S=coo_matrix(((np.einsum('tai,kij->tkaj',G,basis)*sh[:,None,None,None]).ravel(),
                   (shape_row,shape_col)),shape=(len(T)*5,z.size)).tocsr()[:,free_dofs]
        reg=np.repeat(np.where(free<n,1.3,.25),3)
        K=vstack((diags(d)@AV,.85*(P@AV),S,diags(reg)),format='csr')
        rhs=np.r_[d*(np.clip(J,.968,1.032)-J),.85*(coarse_target-P@J),
                  (-sh[:,None]*H).ravel(),np.zeros(len(reg))]
        step=lsmr(K,rhs,atol=2e-5,btol=2e-5,maxiter=160)[0].reshape(-1,3)
        norm=np.linalg.norm(step,axis=1)
        if not np.isfinite(norm).all():break
        step*=np.minimum(1.,.04/np.maximum(norm,1e-20))[:,None]
        prev=joint_merit(D)
        pool=[]
        for rate in (1.,.5,.25,.125):
            y=z.copy();y[free]+=rate*step
            if np.linalg.norm(y[:n]-first[:n],axis=1).max()>clamp:continue
            DF=F(y);check=np.linalg.det(DF)
            if check.min()<max(1e-8,.90*J.min()):continue
            m=joint_merit(DF)
            if m<prev:pool.append((m,-rate,y))
        if not pool:break
        _,_,z=min(pool,key=lambda q:q[:2])
    assert np.array_equal(z[fixed],first[fixed])
    return z

# Separate the source of high-angle failure into constraints that are
# immutable (pinned), can move internally with the skin held, or require
# changes to the skin. Also measure lattice and cage-conditioning effects.
from scipy.sparse.csgraph import connected_components
boundary_dist=np.minimum(cKDTree(rest[pins0]).query(centroids)[0],cKDTree(rest[pins1]).query(centroids)[0])
cond_edges=np.linalg.cond(solid.edges(rest))
is_free=classes<0
free_per_element=is_free[T].sum(axis=1)
internal_free=((T>=n)&is_free[T]).sum(axis=1)
surface_state=(T<n).sum(axis=1)
reference_volume=solid.volumes
tissue_volume=float(reference_volume.sum())
tet_face=np.concatenate([np.sort(np.delete(T,i,axis=1),axis=1) for i in range(4)])
face_owner=np.tile(np.arange(len(T)),4)
f_order=np.lexsort(tet_face.T[::-1])
aa=tet_face[f_order]
matched=np.flatnonzero(np.all(aa[1:]==aa[:-1],axis=1))
u=face_owner[f_order[matched]];v=face_owner[f_order[matched+1]]
assert np.all(u!=v)
dual=csr_matrix((np.ones(2*len(u),np.uint8),(np.r_[u,v],np.r_[v,u])),shape=(len(T),len(T)))
def mobility(z,degree,mode):
    exact=np.linalg.det(solid.edges(z)@solid.inverse)
    rounded=np.linalg.det(F(z))
    choose=lambda J:(J<.95)|(J>1.05)
    bad=choose(rounded)
    q=rounded[bad]
    bad_ids=np.flatnonzero(bad)
    total=int(bad.sum())
    delta=np.abs(rounded-exact)
    G=solid.edges(z)@solid.inverse
    C=np.stack([np.cross(G[:, :, 1],G[:, :, 2]),np.cross(G[:, :, 2],G[:, :, 0]),np.cross(G[:, :, 0],G[:, :, 1])],axis=2)
    e=np.einsum('tik,tjk->tij',grad,C,optimize=True)
    power=np.sum(e**2,axis=2)
    free_mobility=np.sqrt(np.sum(power*is_free[T],axis=1))
    inner_mobility=np.sqrt(np.sum(power*((T>=n)&is_free[T]),axis=1))
    residual=np.maximum(.95-rounded,rounded-1.05)
    lower_bound=np.maximum(residual,0.)/np.maximum(inner_mobility,1e-30)
    def group(m):
        ids=m&bad
        return dict(elements=int(m.sum()),outside=int(ids.sum()),badTissueFraction=float(reference_volume[ids].sum()/tissue_volume),
                    meanAbsViolation=float(residual[ids].mean()) if ids.any() else None)
    count,labels=connected_components(dual[bad_ids][:,bad_ids],directed=False)
    component=[]
    if total:
        sizes=np.bincount(labels)
        for i in np.argsort(-sizes)[:8]:
            ids=bad_ids[labels==i]
            component.append(dict(size=int(sizes[i]),materialVolumeMm3=float(reference_volume[ids].sum()),
                centerMm=centroids[ids].mean(axis=0).tolist(),maxViolation=float(residual[ids].max())))
    return dict(degree=degree,mode=mode,outside=total,exactOutside=int(choose(exact).sum()),
        latticeOnly=int((bad&~choose(exact)).sum()),latticeMaxJ=float(delta.max()),
        totalTissueInViolationFraction=float(reference_volume[bad].sum()/tissue_volume),
        immutable=group(free_per_element==0),internalPossible=group(internal_free>0),
        mustMoveSkin=group((internal_free==0)&(free_per_element>0)),
        poorCondition=group(cond_edges>=np.quantile(cond_edges,.95)),
        narrowPinBand=group(boundary_dist<=3.),
        surfaceBurden=[group(surface_state==k) for k in range(5)],
        components=int(count),dominantClusters=component,
        percentOfMovableFailuresWithLinearBoundOverPointOneMm=(
            100*float((lower_bound[bad&(inner_mobility>0)]>.1).mean()) if (bad&(inner_mobility>0)).any() else None),
        totalAbsVolumeMismatch=float(np.sum(reference_volume*np.abs(rounded-1.))/tissue_volume),
        allPinsUnchanged=True,motionCertified=False,releaseEligible=False)

# The old cage offers no interior-only correction in the failing elements.
# Use free-surface tangent motion preferentially, without freezing the skin
# or restricting the solver to the prior nearly uniform displacement cap.
# This is a diagnostic candidate, not a validated model.
def normals(z):
    x=z[faces]
    nn=np.cross(x[:,1]-x[:,0],x[:,2]-x[:,0])
    w=np.zeros((n,3))
    for k in range(3):np.add.at(w,faces[:,k],nn)
    return w/np.maximum(1e-20,np.linalg.norm(w,axis=1))[:,None]
skin=np.isin(free,np.unique(faces))
nf=len(free)
def weighted_violation(J):
    e=np.maximum(np.abs(J-1.)-.042,0.)
    w=np.sqrt(reference_volume/np.median(reference_volume)).clip(.18,4.)
    return float(np.mean(w*e**2)+.045*np.quantile(e,.995)**2+.015*e.max()**2)
def a_step(z):
    D=F(z)
    J=np.linalg.det(D)
    X=solid.edges(z)@solid.inverse
    C=np.stack([np.cross(X[:,:,1],X[:,:,2]),np.cross(X[:,:,2],X[:,:,0]),np.cross(X[:,:,0],X[:,:,1])],axis=2)
    gg=np.einsum('tik,tjk->tij',grad,C,optimize=True)
    A=coo_matrix((gg.ravel(),(row.ravel(),xyz.ravel())),shape=(len(T),z.size)).tocsr()[:,free_dofs]
    norms=np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel())
    R=np.clip(1/np.sqrt(np.maximum(norms,1e-6)),.15,2.5)*np.sqrt(reference_volume/np.median(reference_volume)).clip(.4,2.5)
    E=J-np.clip(J,.962,1.038)
    R*=np.where(np.abs(E)>0,1.+np.minimum(3.,5*np.abs(E)),.4)
    surf=normals(z)
    vn=np.zeros((nf,3))
    vn[skin]=surf[free[skin]]
    normal=coo_matrix((vn.ravel(),(np.repeat(np.arange(nf),3),np.arange(3*nf))),shape=(nf,3*nf)).tocsr()
    K=vstack((diags(R)@A,.7*normal,diags(np.full(3*nf,.10))),format='csr')
    d=lsmr(K,np.r_[-R*E,np.zeros(4*nf)],atol=7e-6,btol=7e-6,maxiter=200)[0].reshape(-1,3)
    dn=np.sum(d*vn,axis=1)[:,None]*vn
    dt=d-dn
    dn*=np.minimum(1.,.045/np.maximum(np.linalg.norm(dn,axis=1),1e-30))[:,None]
    dt*=np.minimum(1.,.30/np.maximum(np.linalg.norm(dt,axis=1),1e-30))[:,None]
    d=dt+dn
    base_merit=weighted_violation(J)
    trial=[]
    for f in (1.,.5,.25,.125):
        y=z.copy()
        y[free]+=f*d
        j=np.linalg.det(F(y))
        if j.min()<=0 or weighted_violation(j)>=base_merit:continue
        metrics=shape_metrics(y)
        if metrics['surfaceOutside']:continue
        trial.append((weighted_violation(j),f,y))
    return min(trial,key=lambda t:t[:2]) if trial else None
rows=[]
q=base.copy()
for degree in np.arange(47.5,90.01,2.5):
    degree=float(degree)
    pose=frames[degree]
    pin=boundary_targets(rest,fixed,classes,pose,center,scale)
    y=solid.predict_boundary(q,pin)
    if np.linalg.det(F(y)).min()<=0:
        print('TANGENT_STOP '+json.dumps(dict(degree=degree,reason='predictor inversion')),flush=True)
        break
    z=y.copy()
    steps=[]
    for j in range(12):
        change=a_step(z)
        if change is None:break
        score,f,z=change
        steps.append([score,f])
    assert np.array_equal(z[fixed],pin)
    report=dict(degree=degree,before=shape_metrics(y),after=shape_metrics(z),steps=steps,
        sweptFailures=certify(F(q),F(z))['unresolvedCount'],
        maxPoseCorrectionMm=float(np.linalg.norm(z[:n]-y[:n],axis=1).max()),
        releaseEligible=False,motionCertified=False)
    if degree in (50.,60.,70.,80.,90.):
        report['mobility']=mobility(z,degree,'tangent')
        report['staticNonAdjacentUnresolved']=screen_linear_motion(z[:n],z[:n],faces,max_depth=0)['unresolvedCount']
        report['sampledActualBones']=contact.scan(z,pose)[0]
    rows.append(report)
    print('TANGENT_HIGH '+json.dumps(report,allow_nan=False),flush=True)
    (area/'high-angle-tangent.json').write_text(json.dumps(rows,allow_nan=False,indent=2)+'\n')
    q=z
