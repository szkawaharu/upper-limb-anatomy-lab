"""Audit native 53.375–53.5 degree bridge interval against both bones and local geometry."""
import hashlib,json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
import trimesh
from material_pose import boundary_targets,material_to_world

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


rigdir=items/'wide-rig'
grid_sha='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
grid=rigdir/'targets.json'
assert sha(grid)==grid_sha



all_poses=read(grid)['poses']
base=read(items/'previous/wide-study.json')
assert base['file']=='45-56-moving-witness.npz' and base['gridSha256']==grid_sha and base['lastDegree']==53.5
packed=items/'previous'/base['file']
assert [r['elev'] for r in base['rows']]==[53.5,53.625]
assert base['rows'][0]['canSeedNextDiagnostic'] and not base['rows'][1]['canSeedNextDiagnostic']
prior_manifest=read(items/'source-53375/wide-study.json')
prior_path=items/'source-53375/45-56-face-guard.npz'
assert prior_manifest['file']==prior_path.name and prior_manifest['lastDegree']==53.375
assert sha(prior_path)==prior_manifest['sha256']==base['inheritedShapeSha256']
previous_cert=read(items/'verified-53375/swept-53125-to-53375.json')
assert previous_cert['allAssignedIntervalsPassed'] and previous_cert['shapesSha256']==sha(prior_path)
assert previous_cert['frameGridSha256']==grid_sha and previous_cert['rows'][-1]['angles']==[53.25,53.375]
poses=all_poses[67:69]
assert [q['elev'] for q in poses]==[53.375,53.5]
assert all(p['a']==poses[0]['a'] for p in poses)
assert sha(packed)==base['sha256']
with np.load(packed,allow_pickle=False) as z, np.load(prior_path,allow_pickle=False) as prior:
    assert np.array_equal(z['angles'],[45,45.5,46,46.5,47,47.5,48,48.5,49,49.25,49.5,49.75,50]+[50.25+i/4 for i in range(12)]+[53.125,53.25,53.375,53.5])
    assert np.array_equal(z['faces'],faces) and np.array_equal(prior['faces'],faces)
    assert np.array_equal(z['angles'][:28],prior['angles'])
    assert z['nodes'][:28].tobytes()==prior['nodes'].tobytes()
    nodes=z['nodes'][27:].copy()
for k,p in enumerate(poses):
    assert np.linalg.norm(nodes[k][fixed]-boundary_targets(rest,fixed,classes,p,center,scale),axis=1).max()<1e-8
out=items/'wide-audit'; out.mkdir()
first,last=0,1
def tangent(x):
    y=x[faces]
    return (y[:,1:]-y[:,:1]).transpose(0,2,1)
D=tangent(rest)
normalizer=np.linalg.inv(np.linalg.cholesky(D.transpose(0,2,1)@D).transpose(0,2,1))
def surface_diagnostic(x):
    A=tangent(x)@normalizer
    s=np.linalg.svd(A,compute_uv=False)
    return dict(min=float(s[:,1].min()),max=float(s[:,0].max()),
                p01=float(np.quantile(s[:,1],.01)),p99=float(np.quantile(s[:,0],.99)),
                outside025To4=int(((s[:,1]<.25)|(s[:,0]>4)).sum()))
rows=[]
path=out/'swept-53375-to-535.json'
meta=dict(rows=rows,frameGridSha256=grid_sha,shapesSha256=sha(packed),
          productAccepted=False,equilibriumCertified=False,direction='outbound')
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()

for i in range(first,last):
    j=i+1
    a,b,x,y=poses[i],poses[j],nodes[i],nodes[j]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    row.update(angles=[a['elev'],b['elev']],surfaceDiagnostic=[surface_diagnostic(x),surface_diagnostic((x+y)*.5),surface_diagnostic(y)])
    print('EDGE_SURFACE_DIAGNOSTIC '+json.dumps(dict(angles=row['angles'],samples=row['surfaceDiagnostic'])),flush=True)
    rows.append(row)
    print('EDGE_53375_535_SWEEP '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
        volumeUnresolved=J['unresolvedCount'],distinct=distinct['allNonadjacentPairsSeparatedByScreen'],
        distinctUnresolved=distinct['unresolvedCount'],shared=shared['allSharedPairsSeparatedBeyondSharedFeature'],
        sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
    for key,file,digest in [('b','FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
                            ('scapula','FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')]:
        bonepath=Path('/tmp/upper-limb-atlas')/file
        assert sha(bonepath)==digest
        bone=trimesh.load_mesh(bonepath,process=True)
        assert bone.is_watertight and bone.is_winding_consistent
        bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
        def signed(q):
            lo,hi=bone.bounds
            box=np.linalg.norm(np.maximum(np.maximum(lo-q,q-hi),0),axis=1)
            value=-box
            inside=np.flatnonzero(box==0)
            for start in range(0,len(inside),128):
                ii=inside[start:start+128]
                _,d,_=trimesh.proximity.closest_point(bone,q[ii])
                value[ii]=np.where(bone.contains(q[ii]),d,-d)
            return value
        label='clavicle' if key=='b' else 'scapula'
        boundpath=rigdir/f'rig-bound-{label}.json'
        bound=read(boundpath)
        assert bound['bone']==label and bound['gridSha256']==grid_sha
        assert bound['quaternionAndFieldFloatingPointExact'] is False
        assert bound['poses'][str(i+67)]==a[key] and bound['poses'][str(j+67)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(i+67,j+67)]
        e=float(r0['pointBoundMm'])
        assert 0<=r0['sampleMaxMm']<=e<.05
        reserve=float(np.ceil(e*1000)/1000)
        b0,b1=a[key],b[key]
        assert b0['rest']==b1['rest']
        to_mm=lambda local:(local+np.asarray(b0['rest'])-center)/scale
        result=screen_triangle_depth(rest[faces],material_to_world(x[:n],a,center,scale)[faces],
            material_to_world(y[:n],b,center,scale)[faces],b0['q'],b1['q'],b0['p'],b1['p'],scale,to_mm,
            signed,tolerance=.100-reserve,max_cells=2000000,relative_bound=True)
        result.update(rigReserveMm=reserve,rigBoundSha256=sha(boundpath),combinedCertifiedUpperMm=(result['maxCertifiedUpperIncreaseMm']+reserve if result['allTriangleDepthIntervalsWithinGuard'] else None))
        row['bones'][key]=result
        print('EDGE_53375_535_SWEEP_BONE '+json.dumps(dict(indices=[i,j],bone=key,
                   depthPass=result['allTriangleDepthIntervalsWithinGuard'],
                   sampled=result['maxObservedIncreaseMm'],unresolved=result['unresolvedCells'],
                   combined=result['combinedCertifiedUpperMm'])),flush=True)
        path.write_text(json.dumps(meta,indent=2)+'\n')
    row['passed']=bool(J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and
        shared['allSharedPairsSeparatedBeyondSharedFeature'] and
        all(d['allTriangleDepthIntervalsWithinGuard'] and d['combinedCertifiedUpperMm']<=.100 for d in row['bones'].values()))
    path.write_text(json.dumps(meta,indent=2)+'\n')
meta['allAssignedIntervalsPassed']=len(rows)==last-first and all(r['passed'] for r in rows)
path.write_text(json.dumps(meta,indent=2)+'\n')
print('EDGE_53375_535_SWEEP_SUMMARY '+json.dumps(dict(
    angles=[poses[first]['elev'],poses[last]['elev']],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)
