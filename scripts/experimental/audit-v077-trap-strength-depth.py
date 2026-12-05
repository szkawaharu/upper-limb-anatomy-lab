"""Continuous clavicle triangle-depth audit of verified stronger trapezius path intervals.
Uses stored float32 linear muscle motion and endpoint SLERP; optionally reserves the normal rig gap.
"""
import os,json,hashlib
from pathlib import Path
import numpy as np
import trimesh
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
from volumetric_reference import Solid
from material_pose import boundary_targets
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
bridge_dir=Path(os.environ['QA_RESUME'])
final_dir=Path(os.environ['QA_FINAL'])
reverse_dir=Path(os.environ['QA_REVERSE'])
out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
b,f,r=[json.loads((d/'report.json').read_text()) for d in (bridge_dir,final_dir,reverse_dir)]
assert b['lastAcceptedIndex']==87 and f['completed'] and f['lastAcceptedIndex']==96
assert f['stretchStrength']==r['stretchStrength']==1000 and r['reverseProfile']=='strong-short'
assert r['independentReverseSolve'] and r['requestedSegmentCompleted'] and r['lastAcceptedIndex']==87
assert r['sourceRunId']==47505719050 and r['sourceReportSha256']==sha(final_dir/'report.json')
assert f['sourceRunId']==46982598494 and f['sourceReportSha256']==sha(bridge_dir/'report.json')
assert r['seedSha256']==f['rows'][-1]['sha256']=='b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3'
assert b['rows'][-1]['sha256']==f['seedSha256']=='e1f47c13fa7d3415bea346c70c6ec2703631696f939ec147a8a5393534f457ce'
assert r['rows'][-1]['sha256']=='ffad8b12c9a05366490c304644315ef53fd492781b450ae5a41d082cd3250491'
target=bridge_dir/'targets.json'
assert sha(target)==b['frameGridSha256']==f['frameGridSha256']==r['frameGridSha256']
grid=json.loads(target.read_text());poses=grid['poses'];scale=grid['worldUnitsPerMm']
assert grid['stepDeg']==.09375 and len(poses)==97
direction=os.environ['QA_DIRECTION']
assert direction in ('forward','forward-normal','reverse','reverse-neutral')
source_runs=[46982598494,47505719050,47509527583]
neutral_report_sha=None
if direction=='forward-normal':
    prefix_dir=Path(os.environ['QA_PREFIX'])
    prefix_target=prefix_dir/'targets.json'
    p=json.loads((prefix_dir/'report.json').read_text())
    assert sha(prefix_dir/'report.json')==b['resumeSourceReportSHA256']
    assert sha(prefix_target)==p['frameGridSha256']
    coarse=json.loads(prefix_target.read_text())
    assert p['stepDeg']==.375 and coarse.get('stepDeg',p['stepDeg'])==.375
    assert coarse['worldUnitsPerMm']==scale and len(coarse['poses'])==25
    for k,v in enumerate(coarse['poses']):
        assert v['elev']==k*p['stepDeg']
        assert v['a']==poses[4*k]['a'] and v['b']==poses[4*k]['b']
    indices=[*range(0,85,4),86,87,88,92,96]
    assert [row['index'] for row in p['rows']]==list(range(1,22))
    base=[(prefix_dir,dict(p['initial'],index=0,index_scale=4))]
    for e in p['rows']:
        i=e['index']*4
        base.append((prefix_dir,dict(e,index=i,fromIndex=i-4,index_scale=4)))
    bridge=[(bridge_dir,e) for e in b['rows']]
    end=[(final_dir,e) for e in f['rows']]
    sources=base+bridge+end
    chain=[e for _,e in sources[1:]]
    source_runs=[46905676608,46982598494,47505719050]
elif direction=='reverse-neutral':
    neutral_dir=Path(os.environ['QA_NEUTRAL'])
    neutral_report=neutral_dir/'report.json'
    neutral_report_sha=sha(neutral_report)
    nr=json.loads(neutral_report.read_text())
    assert nr['reverseProfile']=='strong-resume' and nr['stretchStrength']==1000
    assert nr['independentReverseSolve'] and nr['completed'] and nr['neutralReturnPassed'] and nr['lastAcceptedIndex']==0
    assert nr['resumeRunId']==47509527583 and nr['resumeReportSha256']==sha(reverse_dir/'report.json')
    assert nr['sourceRunId']==47505719050 and nr['sourceReportSha256']==sha(final_dir/'report.json')
    assert nr['seedSha256']==r['rows'][-1]['sha256'] and nr['frameGridSha256']==sha(target)
    assert nr['rows'][-1]['sha256']=='17cdfa7c95f1e34f34e0351b6f9cfdbe20eb58b629a108847b8cf96210ab9559'
    indices=[87,86,*reversed(range(0,85,4))]
    chain=nr['rows']
    sources=[(reverse_dir,r['rows'][-1]),*((neutral_dir,row) for row in chain)]
    source_runs.append(47518961327)
else:
    indices=[87,88,92,96] if direction=='forward' else [96,92,88,87]
    chain=f['rows'] if direction=='forward' else r['rows']
    sources=[(bridge_dir,b['rows'][-1]),*((final_dir,row) for row in chain)] if direction=='forward' else [(final_dir,f['rows'][-1]),*((reverse_dir,row) for row in chain)]
assert [(row['fromIndex'],row['index']) for row in chain]==list(zip(indices,indices[1:]))
assert all(row['passed'] for row in chain)
nodes={};solid=None;hashes={}
for folder,e in sources:
    path=folder/e['file'];assert sha(path)==e['sha256']
    with np.load(path,allow_pickle=False) as a:
        i=int(a['index'])*e.get('index_scale',1);assert i==e['index'] and i not in nodes
        if solid is None:
            solid=Solid(a['rest'],a['tets'],a['fixed']);faces=a['faces'].copy();center=a['center'].copy();classes=a['classes'].copy()
        for k,v in [('rest',solid.rest),('tets',solid.tets),('fixed',solid.fixed),('faces',faces),('center',center),('classes',classes)]:
            assert np.array_equal(a[k],v),k
        z=a['nodes'].copy()
        assert np.linalg.norm(z[solid.fixed]-boundary_targets(solid.rest,solid.fixed,classes,poses[i],center,scale),axis=1).max()<1e-9
        nodes[i]=z.astype(np.float32).astype(float);hashes[str(i)]=e['sha256']
assert list(nodes)==indices
selected=list(zip(indices,indices[1:]))
group=None
if direction=='reverse-neutral':
    group=int(os.environ['QA_GROUP']);assert group in range(4) and len(selected)==23
    selected=selected[group*6:(group+1)*6]
    assert selected
elif direction=='forward-normal':
    group=int(os.environ['QA_GROUP']);assert group in range(5) and len(selected)==26
    selected=selected[group*6:(group+1)*6]
    assert selected
normal_path=os.environ.get('QA_NORMAL_RIG_BOUND')
reserve=0.
bounds_sha=None
if normal_path:
    # Same neutral SC center and rigid mesh. If either depth is positive,
    # the world query is within one mesh radius of SC, so the inverse-map
    # discrepancy is bounded by the bound for rotations at that radius.
    normal_path=Path(normal_path)
    bounds_sha=sha(normal_path)
    assert bounds_sha=='66904b23b36ae4fd632939ed0777fc0b60b44ab4815540111a8ce39337c27786'
    normal=json.loads(normal_path.read_text())
    all_pairs=list(zip([*range(0,85,4),86,87,88,92],[*range(4,85,4),86,87,88,92,96]))
    assert normal['intervals']==26 and normal['atlasVertices']==15336
    assert 152.20 < normal['radiusMm'] < 152.22
    assert [(e['fromIndex'],e['toIndex']) for e in normal['rows']]==all_pairs
    assert all(0 < e['pointBoundMm'] < .018 for e in normal['rows'])
    assert direction in ('forward-normal','reverse','reverse-neutral')
    reserve=.018
tolerance=.1-reserve
retry=True
budget=int(os.environ.get('QA_MAX_CELLS','8000000'))
assert budget==8000000
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text());assert scale==cal['scale']
path=Path('/tmp/upper-limb-atlas/FMA13322.stl')
assert sha(path)=='f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'
bone=trimesh.load_mesh(path,process=True);assert bone.is_watertight
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
def signed_query(v):
    lo,hi=bone.bounds
    box=np.linalg.norm(np.maximum(np.maximum(lo-v,v-hi),0),axis=1)
    signed=-box
    ids=np.flatnonzero(box==0)
    for k in range(0,len(ids),128):
        use=ids[k:k+128]
        _,d,_=trimesh.proximity.closest_point(bone,v[use])
        signed[use]=np.where(bone.contains(v[use]),d,-d)
    return signed
synthetic()
n=int(faces.max()+1);rest=solid.rest[:n];rows=[]
report=dict(direction=direction,group=group,expectedIntervals=selected,relativeTaylorBound=retry,maxCells=budget,sourceRuns=source_runs,independentReverse=direction.startswith('reverse'),neutralReportSha256=neutral_report_sha,sourceReverseReportSha256=sha(reverse_dir/'report.json'),snapshotSha256=hashes,bone='clavicle',boneSha256=sha(path),
    motion='stored float32 muscle vertices linear; clavicle endpoint SLERP',actualRigBetweenKnotsCertified=False,
    normalRigBoundSha256=bounds_sha,normalRigDepthReserveMm=reserve,slerpDepthGuardMm=tolerance,
    allBonesValidated=False,productAccepted=False,rows=rows)
for i,j in selected:
    x,y=nodes[i],nodes[j];ba,bb=poses[i]['b'],poses[j]['b'];assert ba['rest']==bb['rest']
    if normal_path:
        assert ba['p']==bb['p']==ba['rest']==cal['landmarks']['SC']
    # a=trunk identity for this grid, source and material charts coincide.
    assert poses[i]['a']==poses[j]['a']==poses[0]['a']
    to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
    result=screen_triangle_depth(rest[faces],(x[:n]*scale+center)[faces],(y[:n]*scale+center)[faces],
        ba['q'],bb['q'],ba['p'],bb['p'],scale,to_mm,signed_query,tolerance=tolerance,max_cells=budget,relative_bound=retry)
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(fromIndex=i,toIndex=j,fromDeg=i*.09375,toDeg=j*.09375,boneDepth=result,volume=J,distinct=distinct,shared=shared,
        passed=bool(result['allTriangleDepthIntervalsWithinGuard'] and J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature']))
    rows.append(row);(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('V077_STRONG_DEPTH_AUDIT '+json.dumps(dict(fromIndex=i,toIndex=j,passed=row['passed'],boneDepth=result,
        volumeUnresolved=J['unresolvedCount'],distinctUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
assert len(rows)==len(selected)
report['allIntervalsPassed']=all(r['passed'] for r in rows)
report['normalRigClavicleDepthForStoredMusclePassed']=bool(normal_path and report['allIntervalsPassed'])
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('V077_STRONG_DEPTH_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','snapshotSha256')}),flush=True)
if not report['allIntervalsPassed']:raise SystemExit(2)
