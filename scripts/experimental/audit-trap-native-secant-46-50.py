"""Resume at verified 45 degrees and solve coupled neighboring volume constraints."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from material_pose import boundary_targets
from coupled_tet_frontier import repair_coupled_volume
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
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
assert grid_sha=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
grid=read(gridfile); ps=grid['poses'][30:41]
assert grid['worldUnitsPerMm']==scale and [q['elev'] for q in ps]==[45+i/2 for i in range(11)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    a=read(root/f'rig-bound-{label}.json')
    assert a['bone']==label and a['gridSha256']==grid_sha
    assert all(a['poses'][str(i+30)]==pose[key] for i,pose in enumerate(ps))
    reserve[key]=[round(float(np.ceil(z['pointBoundMm']*1000)/1000),3) for z in a['rows'][30:40]]
    assert len(reserve[key])==10 and max(reserve[key])<.05


old=items/'previous'
prior=read(old/'wide-study.json')
v0,=[q for q in prior['variants'] if q['mode']=='strain-aware']
assert v0['lastDegree']==45.5 and not v0['rows'][-1]['canSeedNextDiagnostic']
assert prior['gridSha256']==grid_sha
src=old/v0['file']
assert src.parent==old and sha(src)==v0['sha256']=='68d7da54310c667cca9b5b29f92af685c9f28bdaa7ae28fad8c7f9b4efd3e241'
with np.load(src,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],[45,45.5]) and np.array_equal(faces,f['faces'])
    packed=[x.copy() for x in f['nodes']]
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert all(np.linalg.norm(x[fixed]-pins(ps[i]),axis=1).max()<1e-8 for i,x in enumerate(packed))
F=lambda z:solid.edges(z.astype('f4').astype(float))@solid.inverse
bad=lambda j:int(((j<.95)|(j>1.05)).sum())
def report(z):
    A=F(z); j=np.linalg.det(A); s=np.linalg.svd(A,compute_uv=False)
    return dict(nonpositive=int((j<=1e-9).sum()),outsideFloat32=bad(j),minJ=float(j.min()),maxJ=float(j.max()),
                minStretch=float(s[:,-1].min()),maxStretch=float(s[:,0].max()),
                extremeCount=int(((s[:,-1]<.2)|(s[:,0]>5)).sum()))

area=items/'wide-study'; area.mkdir(exist_ok=True)
summary=dict(gridSha256=grid_sha,inheritedShapeSha256=sha(src),acceptedForRelease=False,rows=[])
as32=lambda x:x.astype('f4').astype(float)
for i,pose in enumerate(ps[2:],2):
    prev0,prev=packed[-2:]
    target=pins(pose)
    trial=[]
    row=dict(index=i,elev=pose['elev'],trials=trial,canSeedNextDiagnostic=False)
    selected=None
    # Same exact attachments and data, no rejected shape used to start a step.
    for gain in (.96,.88,.80,1.0):
        predict=solid.predict_boundary(prev+gain*(prev-prev0),target)
        assert np.array_equal(predict[fixed],target)
        z,repair=repair_coupled_volume(solid,predict)
        numeric=report(z)
        v=certify(F(prev),F(z))
        info=dict(gain=gain,**numeric,coupledRepair=repair,volumeUnresolved=v['unresolvedIds'])
        trial.append(info)
        if not v['allElementsWithinGuard']:continue
        x,y=as32(prev[:n]),as32(z[:n])
        distinct=screen_linear_motion(x,y,faces)
        shared=audit_shared_motion(x,y,faces)
        info.update(distinctUnresolved=distinct['unresolved'],sharedUnresolved=[g['unresolved'] for g in shared['groups']])
        if not distinct['allNonadjacentPairsSeparatedByScreen'] or not shared['allSharedPairsSeparatedBeyondSharedFeature']:
            continue
        probes=contact.scan(z,pose)[0]
        info['pointContact']=probes
        if max(b['maxDepthIncreaseMm'] for b in probes)>=.05:continue
        quality=max(numeric['maxStretch'],1/numeric['minStretch'])
        candidate=(quality,gain,z)
        if selected is None or candidate[:2]<selected[:2]:selected=candidate
        # Avoid redundant variants once two admissible trajectories exist.
        if sum('pointContact' in t and max(b['maxDepthIncreaseMm'] for b in t['pointContact'])<.05 for t in trial)>=2:break
    if selected is not None:
        quality,gain,z=selected
        assert np.array_equal(z[fixed],target)
        row.update(canSeedNextDiagnostic=True,selectedGain=gain,worstPrincipalStretchOrInverse=quality)
        packed.append(z.copy())
    summary['rows'].append(row)
    print('EDGE_SECANT_SHAPE '+json.dumps(row),flush=True)
    if selected is None:break
out=area/'45-50-secant.npz'
np.savez_compressed(out,nodes=np.asarray(packed),faces=faces,angles=[p['elev'] for p in ps[:len(packed)]])
summary.update(lastDegree=ps[len(packed)-1]['elev'],file=out.name,sha256=sha(out))
(area/'wide-study.json').write_text(json.dumps(summary,indent=2)+'\n')
