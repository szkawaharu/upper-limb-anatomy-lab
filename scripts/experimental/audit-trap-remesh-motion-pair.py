"""Test identical attachment displacement and surface at 45 on two volume grids."""
import hashlib, json, os, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation
from scipy.sparse import eye, hstack, vstack, csr_matrix
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import lsmr
from volumetric_reference import Solid
from material_pose import boundary_targets,material_to_bone,material_to_world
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




from rtree import index
area=items/'remesh-pair';area.mkdir(exist_ok=True)
with np.load(items/'remesh'/'rest-alternative.npz',allow_pickle=False) as z:
    rest2=z['nodes'];T2=z['tets']
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['pinned'],fixed)
assert np.array_equal(rest2[:n],rest[:n])
src=items/'previous'/'45-56-isochoric-strain.npz'
proof=read(src.parent/'wide-study.json')
assert proof['file']==src.name and proof['gridSha256']==grid_sha and sha(src)==proof['sha256']
with np.load(src,allow_pickle=False) as z:
    assert z['angles'][0]==45 and np.array_equal(z['faces'],faces)
    base=z['nodes'][0].astype(float)
wide=items/'wide-ninety'/'targets.json'
assert sha(wide)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
frames={p['elev']:p for p in read(wide)['poses']}
assert all(frames[45][k]==ps[0][k] for k in ('a','b','scapula'))
pin0=boundary_targets(rest,fixed,classes,frames[45],center,scale)
assert np.linalg.norm(base[fixed]-pin0,axis=1).max()<1e-8
# Locate each new internal vertex in the exact legacy rest volume. At a
# shared face the interpolation is unique, so choose a deterministic cell.
T=solid.tets; p=rest[T]
lo,hi=p.min(1)-1e-10,p.max(1)+1e-10
props=index.Property();props.dimension=3
tree=index.Index(((i,tuple(np.r_[a,b]),None) for i,(a,b) in enumerate(zip(lo,hi))),properties=props)
loc=[]; weights=[]; err=[]
for x in rest2[n:]:
    ids=np.array(sorted(tree.intersection(tuple(np.r_[x,x]))),dtype=int)
    assert len(ids),'Missing containing bounding box'
    lamb=np.einsum('tij,tj->ti',solid.inverse[ids],x-p[ids,0])
    bary=np.c_[1-lamb.sum(1),lamb]
    pick=np.argmax(bary.min(1))
    b=bary[pick];t=ids[pick]
    assert b.min()>=-1e-8,'Outside of original volume'
    e=float(np.linalg.norm(b@p[t]-x))
    assert e<1e-8
    loc.append(t);weights.append(b);err.append(e)
base2=np.vstack([base[:n],np.einsum('ai,aij->aj',np.array(weights),base[T[np.array(loc)]])])
assert np.array_equal(base2[:n],base[:n])
common=dict(newInternal=len(loc),maxRestEmbedErrorMm=max(err),exactStartSurface=True,releaseEligible=False)
print('VOLUME_PAIR_MAPPING '+json.dumps(common),flush=True)
v1=Solid(rest,T,fixed)
v2=Solid(rest2,T2,fixed)
tri=base[faces]
u=tri[:,1]-tri[:,0];v=tri[:,2]-tri[:,0]
norm=np.linalg.norm(u,axis=1); projection=np.sum(u*v,axis=1)/norm
height=np.linalg.norm(v-projection[:,None]*u/norm[:,None],axis=1)
def tangent(z):
    tr=z[faces]
    du=(tr[:,1]-tr[:,0])/norm[:,None]
    dv=(tr[:,2]-tr[:,0]-projection[:,None]*du)/height[:,None]
    sv=np.linalg.svd(np.stack([du,dv],axis=2),compute_uv=False)
    return dict(min=float(sv[:,1].min()),max=float(sv[:,0].max()),
                outside=int(((sv[:,1]<.25)|(sv[:,0]>4)).sum()))
def report(x,z):
    E=x.edges(z.astype('f4').astype(float))@x.inverse
    J=np.linalg.det(E)
    bad=(J<.95)|(J>1.05)
    return dict(cells=len(J),outOfBand=int(bad.sum()),outOfBandFraction=float(bad.mean()),
        outOfBandVolumeRate=float(x.volumes[bad].sum()/x.volumes.sum()),inverted=int((J<=0).sum()),
        minJ=float(J.min()),maxJ=float(J.max()),surface=tangent(z))
rows=[]
for label,x,anchor in [('legacyExistingWeights',solid,base),('legacyPhysicalVolumeWeights',v1,base),
                       ('alternatePhysicalVolumeWeights',v2,base2)]:
    initial=report(x,anchor)
    for degree in (45,47.5,52.5,60,75,90):
        pose=frames[degree]
        target=boundary_targets(rest,fixed,classes,pose,center,scale)
        if degree==45:z=anchor
        else:
            xr=anchor.copy()
            q=x.predict_boundary(xr,target)
            assert np.array_equal(q[fixed],target)
            z=q
        item=dict(label=label,degree=degree,reference=initial,raw=report(x,z),releaseEligible=False)
        if degree in (45,90):
            item['sampledActualBones']=contact.scan(z,pose)[0]
            item['staticNonAdjacentUnresolved']=screen_linear_motion(z,z,faces,max_depth=0)['unresolvedCount']
        rows.append(item)
        print('VOLUME_PAIR_SAMPLE '+json.dumps(item),flush=True)
        (area/'pair.json').write_text(json.dumps(dict(mapping=common,rows=rows),indent=2,allow_nan=False)+'\n')
