"""Audit altered native 30–18 degree return spans; 18–16 exactly reverses certified motion."""
import hashlib,json,os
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

rigdir=items/'rig-bound'
grid_sha='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
grid=rigdir/'targets.json'
assert sha(grid)==grid_sha
poses=read(grid)['poses']
assert [q['elev'] for q in poses]==[16+i/2 for i in range(29)]
assert all(p['a']==poses[0]['a'] for p in poses)

root=items/'closure'
report=read(root/'closure-report.json')
assert report['frameGridSha256']==grid_sha
checked,=[r for r in report['variants'] if r['label']=='early-quintic']
assert checked['allSweptVolume'] is True and checked['startExact'] is True and checked['endExact'] is True
packed=root/checked['file']
assert packed.parent==root and sha(packed)==checked['sha256']=='58bf35a9c570b6c29f516c1e726f9ca18b0168dcb2a3ae58cfd5d68e3c643743'
with np.load(packed,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'],[p['elev'] for p in poses][::-1])
    nodes=z['nodes'][::-1].copy()
out=items/'outbound/bridge-16-30-outbound.npz'
assert sha(out)==report['outboundSha256']=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
with np.load(out,allow_pickle=False) as z:
    outward=z['nodes']
    assert np.array_equal(nodes[:5],outward[:5]) and np.array_equal(nodes[-1],outward[-1])
# Indices 0..4 are bit-identical to the already certified outward frames;
# reversing those four same time-parametric curves changes no geometric bound.
assert nodes.shape==(29,len(rest),3) and np.isfinite(nodes).all()
for k,pose in enumerate(poses):
    assert np.linalg.norm(nodes[k][fixed]-boundary_targets(rest,fixed,classes,pose,center,scale),axis=1).max()<1e-8
group=int(os.environ['QA_BRIDGE_GROUP'])
assert group in range(4)
rows=[]
path=items/f'swept-return-{group}.json'
meta=dict(group=group,rows=rows,frameGridSha256=grid_sha,shapesSha256=sha(packed),
          productAccepted=False,equilibriumCertified=False,direction='return',precertifiedExactReverse=[[4,3],[3,2],[2,1],[1,0]])
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()

for i in range(28-6*group,22-6*group,-1):
    j=i-1
    a,b,x,y=poses[i],poses[j],nodes[i],nodes[j]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    rows.append(row)
    print('EDGE_RETURN_FULL '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(j,i)]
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
        print('EDGE_RETURN_FULL_BONE '+json.dumps(dict(indices=[i,j],bone=key,
                   depthPass=result['allTriangleDepthIntervalsWithinGuard'],
                   sampled=result['maxObservedIncreaseMm'],unresolved=result['unresolvedCells'],
                   combined=result['combinedCertifiedUpperMm'])),flush=True)
        path.write_text(json.dumps(meta,indent=2)+'\n')
    row['passed']=bool(J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and
        shared['allSharedPairsSeparatedBeyondSharedFeature'] and
        all(d['allTriangleDepthIntervalsWithinGuard'] and d['combinedCertifiedUpperMm']<=.100 for d in row['bones'].values()))
    path.write_text(json.dumps(meta,indent=2)+'\n')
meta['allAssignedIntervalsPassed']=len(rows)==6 and all(r['passed'] for r in rows)
path.write_text(json.dumps(meta,indent=2)+'\n')
print('EDGE_RETURN_FULL_SUMMARY '+json.dumps(dict(group=group,
    angles=[poses[28-6*group]['elev'],poses[22-6*group]['elev']],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)
