"""Audit native 30–41 degree bridge intervals against both bones and local geometry."""
import hashlib,json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
from repair_wide_sweep import repair_wide_sweep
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
grid_sha='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
grid=rigdir/'targets.json'
assert sha(grid)==grid_sha
poses=read(grid)['poses'][:23]
assert [q['elev'] for q in poses]==[30+i/2 for i in range(23)]
assert all(p['a']==poses[0]['a'] for p in poses)
root=items/'previous'
report=read(root/'wide-study.json')
rec,=[r for r in report['variants'] if r['mode']=='strain-aware']
assert report['gridSha256']==grid_sha and rec['lastDegree']==41
assert len(rec['rows'])==23 and rec['rows'][-1]['elev']==41.5 and not rec['rows'][-1]['canSeedNextDiagnostic']
assert all(q['canSeedNextDiagnostic'] and q['outsideFloat32']==0 for q in rec['rows'][:-1])
packed=root/rec['file']
assert packed.parent==root and sha(packed)==rec['sha256']
with np.load(packed,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'],[p['elev'] for p in poses])
    nodes=z['nodes'].copy()
outbound=items/'outbound/bridge-16-30-outbound.npz'
assert sha(outbound)==report['startSha256']=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
with np.load(outbound,allow_pickle=False) as z:
    assert z['angles'][-1]==30 and np.array_equal(nodes[0],z['nodes'][-1])
assert nodes.shape==(23,len(rest),3) and np.isfinite(nodes).all()
for k,pose in enumerate(poses):
    assert np.linalg.norm(nodes[k][fixed]-boundary_targets(rest,fixed,classes,pose,center,scale),axis=1).max()<1e-8

assert sha(packed)=='28a9421272d72c95c6030cf031582ee9fc2e30806ff05bea71b608cdefcbafa0'
rejected=[]
for k in (0,1):
    prev=read(items/'old-sweep'/f'swept-wide-{k}.json')
    assert prev['frameGridSha256']==grid_sha and prev['shapesSha256']==sha(packed)
    for row in prev['rows']:
        assert row['distinct']['allNonadjacentPairsSeparatedByScreen'] and row['shared']['allSharedPairsSeparatedBeyondSharedFeature']
        assert all(z['allTriangleDepthIntervalsWithinGuard'] for z in row['bones'].values())
        if not row['passed']:rejected.append((row['indices'],row['volume']['unresolvedIds']))
assert rejected==[([1,2],[36026]),([7,8],[77587])]
original=nodes.copy()
nodes,repair=repair_wide_sweep(nodes,solid.tets,solid.inverse,solid.free)
changed=np.argwhere(np.any(nodes!=original,axis=2))
assert changed.tolist()==[[2,9887],[7,776]] and np.array_equal(nodes[:,fixed],original[:,fixed])
steps=sorted(set(q for r in repair for q in r['spans']))
assert steps==[1,2,6,7]
out=items/'overlay'; out.mkdir()
dest=out/'30-41-outbound-overlay.npz'
np.savez_compressed(dest,nodes=nodes,angles=[q['elev'] for q in poses],faces=faces)
print('EDGE_WIDE_OVERLAY_EDIT '+json.dumps(dict(repair=repair,newSha256=sha(dest))),flush=True)
rows=[]
path=out/'swept-wide-overlay.json'
meta=dict(rows=rows,frameGridSha256=grid_sha,sourceSha256=sha(packed),shapesSha256=sha(dest),
          changed=changed.tolist(),repair=repair,unchangedAndPreviouslySwept=[i for i in range(22) if i not in steps],
          productAccepted=False,equilibriumCertified=False,direction='outbound')
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()

for i in steps:
    j=i+1
    a,b,x,y=poses[i],poses[j],nodes[i],nodes[j]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    rows.append(row)
    print('EDGE_WIDE_OVERLAY '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        assert bound['poses'][str(i)]==a[key] and bound['poses'][str(j)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(i,j)]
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
        print('EDGE_WIDE_OVERLAY_BONE '+json.dumps(dict(indices=[i,j],bone=key,
                   depthPass=result['allTriangleDepthIntervalsWithinGuard'],
                   sampled=result['maxObservedIncreaseMm'],unresolved=result['unresolvedCells'],
                   combined=result['combinedCertifiedUpperMm'])),flush=True)
        path.write_text(json.dumps(meta,indent=2)+'\n')
    row['passed']=bool(J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and
        shared['allSharedPairsSeparatedBeyondSharedFeature'] and
        all(d['allTriangleDepthIntervalsWithinGuard'] and d['combinedCertifiedUpperMm']<=.100 for d in row['bones'].values()))
    path.write_text(json.dumps(meta,indent=2)+'\n')
meta['allAssignedIntervalsPassed']=len(rows)==len(steps) and all(r['passed'] for r in rows)
path.write_text(json.dumps(meta,indent=2)+'\n')
print('EDGE_WIDE_OVERLAY_SUMMARY '+json.dumps(dict(
    angles=[[poses[i]['elev'],poses[i+1]['elev']] for i in steps],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)
