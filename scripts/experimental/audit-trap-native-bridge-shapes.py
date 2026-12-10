"""Build a bounded diagnostic native bridge between the visually tested 16° and 30° poses."""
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
v=items/'volume'
known=read(v/'high-angle-volume-predictor.json')
record0,=[r for r in known if r['angle']==16 and r['mode']=='corrected-0.25']
known30,=[r for r in known if r['angle']==30 and r['mode']=='corrected-1.0']
assert record0['outside']==0
def load(r):
    p=v/r['file']
    assert p.parent==v and sha(p)==r['sha256']
    with np.load(p,allow_pickle=False) as a:
        assert np.array_equal(a['faces'],faces)
        return a['nodes'].copy()
current=load(record0)
old30=load(known30)
assert np.linalg.norm(current[fixed]-pins(poses[0]),axis=1).max()<1e-8
assert np.linalg.norm(old30[fixed]-pins(poses[-1]),axis=1).max()<1e-8
J,correct=make_volume_corrector(solid)
area=items/'bridge'
area.mkdir(exist_ok=True)
hist=[]
packed=[current.copy()]
summary=dict(frameGridSha256=grid_sha,startSha256=record0['sha256'],rows=hist,
             equilibriumCertified=False,continuousCertified=False,productAccepted=False)
def update():
    (area/'bridge-report.json').write_text(json.dumps(summary,indent=2)+'\n')
for i,pose in enumerate(poses[1:],1):
    target=pins(pose)
    predictor,solver=coupled_boundary_predictor(solid,current,target,1000.)
    assert np.array_equal(predictor[fixed],target)
    j0=J(predictor)
    shape=predictor
    outside=lambda jj:int(((jj<.95)|(jj>1.05)).sum())
    attempts=[]
    if j0.min()>1e-9 and outside(j0):
        for cap in (.20,.45):
            alternative,h=correct(predictor,cap)
            assert np.array_equal(alternative[fixed],target) and J(alternative).min()>1e-9
            attempts.append(dict(capMm=cap,updates=len(h),outside=outside(J(alternative))))
            if outside(J(alternative))<outside(J(shape)):
                shape=alternative
            if not outside(J(shape)):
                break
    F=solid.edges(shape)@solid.inverse
    j=np.linalg.det(F)
    svals=np.linalg.svd(F,compute_uv=False)
    cv=contact.scan(shape,pose)[0]
    passes=bool(j.min()>1e-9 and outside(j)==0 and max(x['maxDepthIncreaseMm'] for x in cv)<.05)
    row=dict(index=i,elev=pose['elev'],usedAsDiagnosticSeed=passes,
             minJ=float(j.min()),maxJ=float(j.max()),outside=outside(j),predictorOutside=outside(j0),
             minStretch=float(svals.min()),maxStretch=float(svals.max()),
             principalOutside02To5=int(((svals[:,-1]<.2)|(svals[:,0]>5)).sum()),
             maxStepMm=float(np.linalg.norm(shape-current,axis=1).max()),
             maxCorrectionMm=float(np.linalg.norm(shape-predictor,axis=1).max()),
             linearBackwardError=solver['linearBackwardError'],pointContact=cv,
             nextIntervalRigReserveMm={k:lst[i-1] for k,lst in reserve.items()},attempts=attempts)
    if i==28:
        d=np.linalg.norm(shape[:n]-old30[:n],axis=1)
        row.update(visibleCandidate30DifferenceP95Mm=float(np.quantile(d,.95)),visibleCandidate30DifferenceMaxMm=float(d.max()))
    hist.append(row)
    print('EDGE_BRIDGE_SHAPE '+json.dumps(row),flush=True)
    if not passes:
        file=area/'failed-shape.npz'
        np.savez_compressed(file,nodes=shape)
        row.update(failedShapeSha256=sha(file))
        update()
        break
    current=shape
    packed.append(shape.copy())
    update()
final=area/'bridge-shapes.npz'
np.savez_compressed(final,nodes=np.asarray(packed),faces=faces,
                    angles=np.asarray([p['elev'] for p in poses[:len(packed)]]))
summary.update(lastDegree=poses[len(packed)-1]['elev'],shapesSha256=sha(final))
update()
