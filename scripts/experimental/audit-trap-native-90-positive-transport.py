"""Resume at verified 45 degrees and solve coupled neighboring volume constraints."""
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

out=area/'positive-transport-90.json'
pose=frames[90]
p1=boundary_targets(rest,fixed,classes,pose,center,scale)
R1,t1=material_to_bone(pose,'b',center,scale)
rotvec=Rotation.from_matrix((R0@R1.T).T).as_rotvec()
new_anchor=(anchor@R0+t0-t1)@R1.T
regional=Rotation.from_rotvec(smooth[:,None]*rotvec).apply(base-anchor)+anchor+smooth[:,None]*(new_anchor-anchor)
assert np.linalg.norm(regional[fixed]-p1,axis=1).max()<1e-8
regional[fixed]=p1
control=solid.predict_boundary(base,p1)
assert np.array_equal(control[fixed],p1)
baseline=shape_metrics(control)
assert baseline['inverted']==0
def displacement(z,reference):
    d=np.linalg.norm((z-reference)[:n],axis=1)
    return dict(p95=float(np.quantile(d,.95)),maximum=float(d.max()))
def meta(z):
    return dict(**shape_metrics(z),changeFromElastic=displacement(z,control),changeFromRegional=displacement(z,regional))
rows=[]; eligible=[]
for a1 in (0.,.15,.3,.45,.6,.75,.9,1.):
    z=control+a1*(regional-control)
    assert np.array_equal(z[fixed],p1)
    q=dict(weight=a1,**meta(z));rows.append(q)
    if q['minJ']>=baseline['minJ'] and not q['surfaceOutside']:eligible.append((q['volumeOutside'],-a1,z,q))
    print('POSITIVE_BLEND '+json.dumps(q),flush=True)
_,_,z,selected=min(eligible,key=lambda x:x[:2])
origin=z.copy()
xyz=T[:,:,None]*3+np.arange(3)
row=np.broadcast_to(np.arange(len(T))[:,None,None],xyz.shape)
grad=np.concatenate((-solid.inverse.sum(1)[:,None,:],solid.inverse),axis=1)
free_dofs=(free[:,None]*3+np.arange(3)).ravel()
steps=[]
def merit(j):
    err=np.maximum(np.abs(j-1.)-.044,0.)
    return float(np.linalg.norm(err)+2.*err.max())
def save():
    out.write_text(json.dumps(dict(rows=rows,selected=selected,steps=steps,exactRig90=True,
        passesContinuousContactOrClinical=False,releaseEligible=False),indent=2)+'\n')
save()
for k in range(24):
    D=F(z);J=np.linalg.det(D)
    if J.min()<baseline['minJ']:break
    M=np.stack((np.cross(D[:,:,1],D[:,:,2]),np.cross(D[:,:,2],D[:,:,0]),np.cross(D[:,:,0],D[:,:,1])),axis=2)
    jac=grad@M.transpose(0,2,1)
    d=np.where(np.abs(J-1.)>.044,1.0,.3)*(1.+2.*np.clip(np.abs(J-1.)-.06,0,1))
    B=coo_matrix(((d[:,None,None]*jac).ravel(),(row.ravel(),xyz.ravel())),shape=(len(J),z.size)).tocsr()[:,free_dofs]
    reg=np.repeat(np.where(free<n,1.4,.30),3)
    system=vstack((B,diags(reg)),format='csr')
    error=np.r_[d*(np.clip(J,.965,1.035)-J),np.zeros(len(reg))]
    s=lsmr(system,error,atol=2e-5,btol=2e-5,maxiter=160)[0].reshape(-1,3)
    step_norm=np.linalg.norm(s,axis=1)
    if not np.isfinite(step_norm).all():break
    s*=np.minimum(1.,.08/np.maximum(step_norm,1e-20))[:,None]
    old=merit(J);choices=[]
    for rate in (1.,.5,.25,.125):
        y=z.copy();y[free]+=rate*s
        drift=displacement(y,origin)
        if drift['maximum']>.35 or drift['p95']>.10:continue
        j=np.linalg.det(F(y))
        if j.min()<baseline['minJ'] or merit(j)>=old:continue
        q=meta(y)
        if q['surfaceOutside']:continue
        choices.append((merit(j),-rate,y,q,drift))
    if not choices:break
    val,rr,z,q,drift=min(choices,key=lambda x:x[:2])
    assert np.array_equal(z[fixed],p1)
    record=dict(step=k+1,rate=-rr,merit=val,driftFromSeed=drift,**q)
    steps.append(record);print('POSITIVE_PROJECTION '+json.dumps(record),flush=True);save()
    if not q['volumeOutside']:break
if steps:
    # Never present a static-only experiment as a continuous accepted pose.
    np.savez_compressed(area/'90-positive-diagnostic-only.npz',angles=[45,90],nodes=np.stack([base,z]),faces=faces)
