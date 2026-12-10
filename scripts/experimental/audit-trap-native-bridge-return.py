"""Integrate the certified outbound overlay and investigate an independently predicted return."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
from bounded_tet_volume import make_volume_corrector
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
bridge=items/'rig-bound'
grid_path=bridge/'targets.json'
grid_sha=sha(grid_path)
assert grid_sha=='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
grid=read(grid_path)
poses=grid['poses']
assert grid['worldUnitsPerMm']==scale and [grid['neck'],grid['axial']]==[0,0]
assert [q['elev'] for q in poses]==[16.+i/2 for i in range(29)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    bounds=read(bridge/f'rig-bound-{label}.json')
    assert bounds['bone']==label and bounds['gridSha256']==grid_sha
    assert bounds['quaternionAndFieldFloatingPointExact'] is False
    assert [(q['fromIndex'],q['toIndex']) for q in bounds['rows']]==[(i,i+1) for i in range(28)]
    assert all(bounds['poses'][str(i)]==pose[key] for i,pose in enumerate(poses))
    reserve[key]=[float(np.ceil(q['pointBoundMm']*1000)/1000) for q in bounds['rows']]
    assert all(0<r<.05 for r in reserve[key])
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)

original=items/'covered'
report=read(original/'bridge-report.json')
assert report['lastDegree']==30 and report['frameGridSha256']==grid_sha and len(report['rows'])==28
source=original/'bridge-shapes.npz'
assert sha(source)==report['shapesSha256']
with np.load(source,allow_pickle=False) as a:
    assert np.array_equal(a['faces'],faces) and np.array_equal(a['angles'],[p['elev'] for p in poses])
    outbound=a['nodes'].copy()
checked={}
for group in range(4):
    sweep=read(items/'outbound-sweeps'/f'swept-bridge-{group}.json')
    assert sweep['frameGridSha256']==grid_sha and sweep['shapesSha256']==sha(source)
    assert [r['indices'] for r in sweep['rows']]==[[i,i+1] for i in range(7*group,7*group+7)]
    checked.update({tuple(r['indices']):r['passed'] for r in sweep['rows']})
affected=sorted(k for k,passed in checked.items() if not passed)
assert affected==[(8,9),(9,10)] and len(checked)==28
repair=items/'repair'
rp=read(repair/'bridge-2050-repair.json')
assert rp['allAssignedIntervalsPassed'] is True and rp['frameGridSha256']==grid_sha and rp['shapesSha256']==sha(source)
assert [r['indices'] for r in rp['rows']]==[list(k) for k in affected] and all(r['passed'] for r in rp['rows'])
patched=repair/'bridge-2050-repair.npz'
assert sha(patched)==rp['fixedFrameSha256']
with np.load(patched,allow_pickle=False) as a:
    assert int(a['index'])==9 and float(a['angle'])==20.5 and np.array_equal(a['faces'],faces)
    z=a['nodes'].copy()
diff=np.flatnonzero(np.any(z!=outbound[9],axis=1))
assert diff.tolist()==[1284] and 0<np.linalg.norm(z[1284]-outbound[9,1284])<.001
assert np.array_equal(z[fixed],outbound[9,fixed]) and classes[1284]<0
outbound[9]=z
area=items/'return-study'; area.mkdir(exist_ok=True)
merged=area/'bridge-16-30-outbound.npz'
np.savez_compressed(merged,nodes=outbound,faces=faces,angles=[p['elev'] for p in poses])
joins=[i for i in range(28) if 9 in (i,i+1)]
assert joins==[8,9]
current=outbound[-1].copy()
J,correct=make_volume_corrector(solid,acceptance_margin=.00015)
stats=[]
shapes=[current.copy()]
def storage(z):return z.astype('f4').astype(float)
def errors(z,margin=0.):
    j=J(z)
    return int(((j<.95+margin)|(j>1.05-margin)).sum())
state=dict(frameGridSha256=grid_sha,outboundOriginalSha256=sha(source),
           outboundRepairSha256=sha(patched),outboundIntegratedSha256=sha(merged),
           inheritedOutboundIntervals=26,repairedOutboundIntervals=2,
           continuousReturnCertified=False,equilibriumCertified=False,productAccepted=False,rows=stats)
print('EDGE_OUTBOUND_MERGED '+json.dumps({k:v for k,v in state.items() if k!='rows'}),flush=True)
def update():
    (area/'return-report.json').write_text(json.dumps(state,indent=2)+'\n')
for i in range(27,-1,-1):
    pose=poses[i]; target=pins(pose)
    predictor,solver=coupled_boundary_predictor(solid,current,target,1000.)
    assert np.array_equal(predictor[fixed],target)
    trial=predictor
    tries=[]
    if J(predictor).min()>1e-9 and errors(predictor,.00015)>0:
        for cap in (.20,.45):
            other,h=correct(predictor,cap)
            assert np.array_equal(other[fixed],target) and J(other).min()>1e-9
            tries.append(dict(capMm=cap,steps=len(h),outsideFloat32=errors(storage(other))))
            if errors(other,.00015)<errors(trial,.00015):
                trial=other
            if errors(other,.00015)==0 and errors(storage(other))==0:
                break
    j=J(storage(trial))
    F=solid.edges(trial)@solid.inverse
    stretch=np.linalg.svd(F,compute_uv=False)
    cv=contact.scan(trial,pose)[0]
    d=np.linalg.norm(trial[:n]-outbound[i,:n],axis=1)
    passed=bool(j.min()>1e-9 and errors(storage(trial))==0
                and max(c['maxDepthIncreaseMm'] for c in cv)<.05)
    row=dict(index=i,elev=pose['elev'],canSeedNextDiagnostic=passed,
             minJFloat32=float(j.min()),maxJFloat32=float(j.max()),outsideFloat32=errors(storage(trial)),
             minStretch=float(stretch.min()),maxStretch=float(stretch.max()),
             maxDeltaMm=float(np.linalg.norm(trial-current,axis=1).max()),
             surfaceDifferenceToOutboundP95Mm=float(np.quantile(d,.95)),
             surfaceDifferenceToOutboundMaxMm=float(d.max()),
             attachEquality=bool(np.array_equal(trial[fixed],target)),
             pointContact=cv,tries=tries)
    stats.append(row)
    print('EDGE_BRIDGE_RETURN_SHAPE '+json.dumps(row),flush=True)
    if not passed:
        fail=area/'rejected-return-frame.npz'
        np.savez_compressed(fail,nodes=trial,index=i)
        row.update(rejectedFrameSha256=sha(fail))
        update()
        break
    current=trial
    shapes.append(trial.copy())
    update()
end=area/'bridge-30-16-return.npz'
np.savez_compressed(end,nodes=np.asarray(shapes),faces=faces,
                    angles=[p['elev'] for p in list(reversed(poses))[:len(shapes)]])
state.update(lastDegree=poses[29-len(shapes)]['elev'],returnShapesSha256=sha(end),
             exactClosureToOutbound=False)
if len(shapes)==29:
    state['exactClosureToOutbound']=bool(np.array_equal(shapes[-1],outbound[0]))
update()
