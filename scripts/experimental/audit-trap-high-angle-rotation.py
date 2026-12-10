"""Probe native cage portability; linear predictions only, never accepted frames."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from material_pose import boundary_targets, material_to_bone
from scipy.spatial.transform import Rotation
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
folder=items/'seed'
report=read(folder/'report.json')
# The archived run stopped at its bounded substage, not the full grid.
assert report['completed'] is False and report['productAccepted'] is False
assert report['boundedStageCompleted'] is True and report['boundedTargetIndex']==report['lastAcceptedIndex']==4
assert report['lastAcceptedDeg']==15.75 and report['direction']=='forward'
last=report['rows'][-1]
assert last['passed'] is True and last['index']==4 and last['elev']==15.75
seed=folder/last['file']
assert seed.parent==folder and sha(seed)==last['sha256']=='89604f5144e5d609a89fc07f43f3fb8691089059f027462fac0045f933bfe58c'
with np.load(seed,allow_pickle=False) as a:
    for key,value in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
        assert np.array_equal(a[key],value),key
    X=a['nodes'].copy()
assert sha(folder/'targets.json')==report['frameGridSha256']=='4133ee34982fb9c342d785675524b7fbb9e20c0300d3b165fa5e418746a79483'
old=read(folder/'targets.json')
base=next(t for t in old['poses'] if t['elev']==15.75)
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.linalg.norm(X[fixed]-pins(base),axis=1).max()<1e-9

coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
poses=read(items/'high-angle-rig.json')
assert [s['angle'] for s in poses]==[0,16,30,45,60,90,0] and poses[0]==poses[-1]
same16=next(t for t in old['poses'] if t['elev']==16)
for k in ('a','b','scapula'):
    for field in ('q','p','rest'):
        np.testing.assert_allclose(poses[1][k][field],same16[k][field],rtol=0,atol=1e-8)
# Compare rotation-aware kinematic seeds against the same archived rig/mesh.
# The attachment weights depend only on the source geometry, not on test angles.
frozen=(classes[fixed]==1).astype(float)
assert set(classes[fixed])=={0,1}
raw=np.zeros(len(rest)); raw[fixed]=frozen
raw[solid.free]=solid.factor.solve(-(solid.coupling@frozen))
assert np.isfinite(raw).all()
weights=np.clip(raw,0.,1.)
G=np.concatenate([-solid.inverse.sum(1)[:,None,:],solid.inverse],axis=1)
F0=solid.edges(X)@solid.inverse
R0,t0=material_to_bone(base,'b',center,scale)
rows=[]

def fraction(rotvec,a,v):
    # Exp(a*[omega,v]); integrate translation in the rotating frame.
    angle=np.linalg.norm(rotvec)
    if angle<1e-9:
        return Rotation.from_rotvec(a[:,None]*rotvec).as_matrix(),a[:,None]*v
    w=np.cross(rotvec,v)
    w2=np.cross(rotvec,w)
    q=a*angle
    t=a[:,None]*v+(2*np.sin(q/2)**2/angle**2)[:,None]*w+((q-np.sin(q))/angle**3)[:,None]*w2
    return Rotation.from_rotvec(a[:,None]*rotvec).as_matrix(),t

for frame in [dict(base,angle=15.75),*poses[1:-1]]:
    angle=frame['angle']
    pose={**frame,'elev':angle,'plane':0}
    target=pins(pose)
    R1,t1=material_to_bone(pose,'b',center,scale)
    R=R1@R0.T
    t=R1@(t0-t1)
    rv=Rotation.from_matrix(R).as_rotvec()
    axis=np.eye(3)
    _,V=fraction(rv,np.ones(3),axis)
    v=np.linalg.solve(V.T,t)
    RR,tt=fraction(rv,weights,v)
    screw=np.einsum('nij,nj->ni',RR,X)+tt
    assert np.linalg.norm(screw[fixed]-target,axis=1).max()<1e-8
    screw[fixed]=target
    # Integrate prescribed, smoothly varying local rotations with exact pins.
    rt=Rotation.from_rotvec(weights[solid.tets].mean(axis=1)[:,None]*rv).as_matrix()
    Ft=rt@F0
    df=(Ft-F0)@G.transpose(0,2,1)*solid.weights[:,None,None]
    b=np.zeros_like(X)
    for j in range(4):
        np.add.at(b,solid.tets[:,j],df[:,:,j])
    sculpt=X.copy()
    sculpt[fixed]=target
    sculpt[solid.free]+=solid.factor.solve(b[solid.free]-solid.coupling@(target-X[fixed]))
    for mode,z in [('harmonic-screw',screw),('rotation-gradient',sculpt)]:
        assert np.isfinite(z).all() and np.array_equal(z[fixed],target)
        if angle==15.75:
            assert np.max(np.abs(X-z)) <1e-8,'identity seed was changed'
        F=solid.edges(z)@solid.inverse
        J=np.linalg.det(F); sv=np.linalg.svd(F,compute_uv=False)
        checks=contact.scan(z,pose)[0]
        row=dict(angle=angle,mode=mode,predictOnly=True,minJ=float(J.min()),maxJ=float(J.max()),
                 nonpositiveTets=int((J<=1e-9).sum()),outOfVolumeBand=int(((J<.95)|(J>1.05)).sum()),
                 minStretch=float(sv.min()),maxStretch=float(sv.max()),contact=checks)
        print('EDGE_ROTATION_SEED '+json.dumps(row),flush=True)
        rows.append(row)
(items/'high-angle-volume-predictor.json').write_text(json.dumps(rows,indent=2)+'\n')
