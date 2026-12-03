"""Full triangle-time clavicle depth guard on the independently solved
reverse path. Stored float32 linear muscle motion and endpoint bone SLERP.
No reverse reuse of forward geometry except the verified starting knot.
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
prefix_dir=Path(os.environ['QA_PREFIX']);bridge_dir=Path(os.environ['QA_RESUME']);final_dir=Path(os.environ['QA_FINAL'])
out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
p,b,f=[json.loads((d/'report.json').read_text()) for d in (prefix_dir,bridge_dir,final_dir)]
reverse_dir=Path(os.environ['QA_REVERSE'])
r=json.loads((reverse_dir/'report.json').read_text())
assert r['independentReverseSolve'] and r['completed'] and r['neutralReturnPassed'] and r['lastAcceptedIndex']==0
assert r['sourceRunId']==47138184333 and r['sourceReportSha256']==sha(final_dir/'report.json')
assert r['seedSha256']==f['rows'][-1]['sha256'] and r['frameGridSha256']==f['frameGridSha256']
assert p['acceptedCount']==21 and b['lastAcceptedIndex']==87 and f['completed'] and f['lastAcceptedIndex']==96
assert b['resumeSourceReportSHA256']==sha(prefix_dir/'report.json') and f['sourceReportSha256']==sha(bridge_dir/'report.json')
target=bridge_dir/'targets.json';assert sha(target)==b['frameGridSha256']==f['frameGridSha256']
grid=json.loads(target.read_text());poses=grid['poses'];scale=grid['worldUnitsPerMm']
assert grid['stepDeg']==.09375 and len(poses)==97
nodes={};solid=None;hashes={}
for folder,entries,mul in [(final_dir,[f['rows'][-1]],1),(reverse_dir,r['rows'],1)]:
    for e in entries:
        path=folder/e['file'];assert sha(path)==e['sha256']
        with np.load(path) as a:
            i=e['index']*mul;assert int(a['index'])==e['index']
            if solid is None:
                solid=Solid(a['rest'],a['tets'],a['fixed']);faces=a['faces'].copy();center=a['center'].copy();classes=a['classes'].copy()
            for k,v in [('rest',solid.rest),('tets',solid.tets),('fixed',solid.fixed),('faces',faces),('center',center),('classes',classes)]:assert np.array_equal(a[k],v),k
            z=a['nodes'].copy()
            assert np.linalg.norm(z[solid.fixed]-boundary_targets(solid.rest,solid.fixed,classes,poses[i],center,scale),axis=1).max()<1e-9
            nodes[i]=z.astype(np.float32).astype(float);hashes[str(i)]=e['sha256']
indices=sorted(nodes,reverse=True);assert indices==list(reversed(list(range(0,85,4))+[86,87,88,92,96]))
assert [(v['fromIndex'],v['index']) for v in r['rows']]==list(zip(indices,indices[1:]))
intervals=list(zip(indices,indices[1:]))
group=int(os.environ['QA_GROUP']);assert group in range(5)
selected=intervals[group*6:(group+1)*6]
assert selected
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
report=dict(group=group,expectedIntervals=selected,relativeTaylorBound=retry,maxCells=budget,sourceRuns=[46905676608,46982598494,47138184333,47202995178],independentReverse=True,sourceReverseReportSha256=sha(reverse_dir/'report.json'),snapshotSha256=hashes,bone='clavicle',boneSha256=sha(path),
    motion='stored float32 muscle vertices linear; clavicle endpoint SLERP',actualRigBetweenKnotsCertified=False,
    allBonesValidated=False,productAccepted=False,rows=rows)
for i,j in selected:
    x,y=nodes[i],nodes[j];ba,bb=poses[i]['b'],poses[j]['b'];assert ba['rest']==bb['rest']
    # a=trunk identity for this grid, source and material charts coincide.
    assert poses[i]['a']==poses[j]['a']==poses[0]['a']
    to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
    result=screen_triangle_depth(rest[faces],(x[:n]*scale+center)[faces],(y[:n]*scale+center)[faces],
        ba['q'],bb['q'],ba['p'],bb['p'],scale,to_mm,signed_query,max_cells=budget,relative_bound=retry)
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(fromIndex=i,toIndex=j,fromDeg=i*.09375,toDeg=j*.09375,boneDepth=result,volume=J,distinct=distinct,shared=shared,
        passed=bool(result['allTriangleDepthIntervalsWithinGuard'] and J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature']))
    rows.append(row);(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('V077_REVERSE_FULL_AUDIT '+json.dumps(dict(fromIndex=i,toIndex=j,passed=row['passed'],boneDepth=result,
        volumeUnresolved=J['unresolvedCount'],distinctUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
assert len(rows)==len(selected)
report['allIntervalsPassed']=all(r['passed'] for r in rows)
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('V077_REVERSE_FULL_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','snapshotSha256')}),flush=True)
if not report['allIntervalsPassed']:raise SystemExit(2)
