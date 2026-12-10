"""Probe native cage portability; linear predictions only, never accepted frames."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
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
rows=[]
prior=X.copy()
for frame in poses[1:-1]:
    angle=frame['angle']
    pose={**frame,'elev':angle,'plane':0}
    for mode,anchor in [('direct',X),('chained',prior)]:
        if mode=='chained' and anchor is None:
            continue
        target=pins(pose)
        z,linear=coupled_boundary_predictor(solid,anchor,target,1000.)
        assert np.linalg.norm(z[fixed]-target,axis=1).max()<1e-9 and np.isfinite(z).all()
        F=solid.edges(z)@solid.inverse
        J=np.linalg.det(F); sv=np.linalg.svd(F,compute_uv=False)
        checks=contact.scan(z,pose)[0]
        row=dict(angle=angle,mode=mode,predictOnly=True,pinDisplacementMaxMm=float(np.linalg.norm(target-X[fixed],axis=1).max()),
                 minJ=float(J.min()),maxJ=float(J.max()),nonpositiveTets=int((J<=1e-9).sum()),
                 outOfVolumeBand=int(((J<.95)|(J>1.05)).sum()),minStretch=float(sv.min()),maxStretch=float(sv.max()),
                 linearBackwardError=linear['linearBackwardError'],contact=checks)
        print('EDGE_HIGH_PREDICTOR '+json.dumps(row),flush=True)
        rows.append(row)
        if mode=='chained':
            prior=z if row['nonpositiveTets']==0 else None
(items/'high-angle-volume-predictor.json').write_text(json.dumps(rows,indent=2)+'\n')
