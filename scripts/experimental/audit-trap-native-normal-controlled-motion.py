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


out=area/'normal-controlled-motion.json'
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
def merit(j):
    err=np.maximum(np.abs(j-1.)-.044,0.)
    return float(np.linalg.norm(err)+3.*err.max())
def normals(z):
    tris=z[faces]
    face=np.cross(tris[:,1]-tris[:,0],tris[:,2]-tris[:,0])
    out=np.zeros_like(z)
    for corner in range(3):np.add.at(out,faces[:,corner],face)
    lengths=np.linalg.norm(out,axis=1)
    out/=np.maximum(lengths,1e-15)[:,None]
    return out,lengths
def project(z,clamp):
    # Apply local volume correction incrementally at the new prescribed
    # pins; never use a flipped predictor as an initial condition.
    first=z.copy()
    N,Nlen=normals(first)
    visible=free<n
    nv=N[free]
    # Original simulation cage is almost entirely visible surface. Constrain
    # across the visible surface strongly, without freezing tangential
    # redistribution over the broad region responsible for the failures.
    eye3=np.eye(3)[None,:,:]
    block=np.where(visible[:,None,None],.30,.25)*np.broadcast_to(eye3,(len(free),3,3)).copy()
    block+=2.1*visible[:,None,None]*(Nlen[free,None,None]>1e-15)*nv[:,:,None]*nv[:,None,:]
    indices=np.arange(len(free))[:,None,None]*3
    coord=np.arange(3)
    ri=np.broadcast_to(indices+coord[None,:,None],block.shape)
    ci=np.broadcast_to(indices+coord[None,None,:],block.shape)
    R=coo_matrix((block.ravel(),(ri.ravel(),ci.ravel())),shape=(3*len(free),3*len(free))).tocsr()
    for k in range(8):
        D=F(z);J=np.linalg.det(D)
        if J.min()<=0 or not ((J<.95)|(J>1.05)).any():break
        M=np.stack((np.cross(D[:,:,1],D[:,:,2]),np.cross(D[:,:,2],D[:,:,0]),np.cross(D[:,:,0],D[:,:,1])),axis=2)
        jac=grad@M.transpose(0,2,1)
        d=np.where(np.abs(J-1.)>.044,1.,.35)*np.where(J<.65,1.+3.*(.65-J),1.)
        B=coo_matrix(((d[:,None,None]*jac).ravel(),(row.ravel(),xyz.ravel())),shape=(len(J),z.size)).tocsr()[:,free_dofs]
        system=vstack((B,R),format='csr')
        error=np.r_[d*(np.clip(J,.968,1.032)-J),np.zeros(R.shape[0])]
        s=lsmr(system,error,atol=2e-5,btol=2e-5,maxiter=160)[0].reshape(-1,3)
        norms=np.linalg.norm(s,axis=1)
        if not np.isfinite(norms).all():break
        s*=np.minimum(1.,.04/np.maximum(norms,1e-20))[:,None]
        accepted=[]
        for rate in (1.,.5,.25,.125):
            y=z.copy();y[free]+=rate*s
            shift=y[:n]-first[:n]
            cross=np.abs(np.einsum('ni,ni->n',shift,N[:n]))
            if np.linalg.norm(shift,axis=1).max()>2.*clamp or cross.max()>.50*clamp:continue
            test=np.linalg.det(F(y))
            if test.min()<max(1e-8,.90*J.min()) or merit(test)>=merit(J):continue
            accepted.append((merit(test),-rate,y))
        if not accepted:break
        _,_,z=min(accepted,key=lambda q:q[:2])
    assert np.array_equal(z[fixed],first[fixed])
    shift=z[:n]-first[:n]
    return z,dict(maxShiftMm=float(np.linalg.norm(shift,axis=1).max()),
                  maxNormalShiftMm=float(np.abs(np.einsum('ni,ni->n',shift,N[:n])).max()),
                  missingNormals=int((Nlen[:n]<1e-15).sum()))
degrees=list(np.arange(45.,90.01,2.5))
rows=[]
def write():
    out.write_text(json.dumps(dict(referenceDeg=45,releaseEligible=False,exactPinnedPoses=True,
        independentContactOrContinuityNotChecked=True,rows=rows),indent=2)+'\n')
q=base.copy()
for i,de in enumerate(degrees):
    pose=p0 if i==0 else frames[de]
    pin=boundary_targets(rest,fixed,classes,pose,center,scale)
    direct=base.copy() if i==0 else solid.predict_boundary(base,pin)
    predicted=q.copy() if i==0 else solid.predict_boundary(q,pin)
    jp=np.linalg.det(F(predicted)); jd=np.linalg.det(F(direct))
    rowdata=dict(degree=de,direct=shape_metrics(direct),incrementalPrediction=shape_metrics(predicted))
    if jp.min()>0 and i:
        z,shift=project(predicted,.12)
        j=np.linalg.det(F(z))
        guard=certify(F(q),F(z))
        rowdata.update(projected=shape_metrics(z),drift=shift,volumeSweepFailures=guard['unresolvedCount'],
                      safeToContinueDiagnostic=bool(j.min()>0))
        if j.min()>0:
            assert np.array_equal(z[fixed],pin)
            q=z
        if de in (55,70,90):
            rowdata['directProfile']=profile(jd);rowdata['incrementalProfile']=profile(j)
    else:
        rowdata['directProfile']=profile(jd);rowdata['incrementalProfile']=profile(jp)
    rows.append(rowdata);write()
    print('NORMAL_CONTROLLED_MOTION '+json.dumps({k:v for k,v in rowdata.items() if not k.endswith('Profile')}),flush=True)
    if jp.min()<=0:
        print('NORMAL_CONTROLLED_HOTSPOTS '+json.dumps(rowdata['incrementalProfile']),flush=True);break

# Retain a distinct, explicitly non-release static artifact for matched visual testing only.
if rows[-1]['degree']==90 and rows[-1].get('safeToContinueDiagnostic'):
    np.savez_compressed(area/'90-normal-diagnostic-only.npz',angles=[45,90],nodes=np.stack([base,q]),faces=faces)
