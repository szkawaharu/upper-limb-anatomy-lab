"""Repair a single float32 volume defect and re-audit only the changed spans."""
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

rigdir=items/'rig-bound'
grid_sha='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
grid=rigdir/'targets.json'
assert sha(grid)==grid_sha
poses=read(grid)['poses']
assert [q['elev'] for q in poses]==[16+i/2 for i in range(29)]
assert all(p['a']==poses[0]['a'] for p in poses)
root=items/'covered'
report=read(root/'bridge-report.json')
assert report['lastDegree']==30 and report['frameGridSha256']==grid_sha
assert [q['index'] for q in report['rows']]==list(range(1,29))
assert all(q['usedAsDiagnosticSeed'] and q['outside']==0 for q in report['rows'])
packed=root/'bridge-shapes.npz'
assert sha(packed)==report['shapesSha256']
with np.load(packed,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'],[p['elev'] for p in poses])
    nodes=z['nodes'].copy()
assert nodes.shape==(29,len(rest),3) and np.isfinite(nodes).all()
for k,pose in enumerate(poses):
    assert np.linalg.norm(nodes[k][fixed]-boundary_targets(rest,fixed,classes,pose,center,scale),axis=1).max()<1e-8

# Exactly one float32 frame falls just below the existing J guard. Only its
# sole free vertex is adjusted; all other sweeps retain bit-identical inputs.
source=read(items/'failed/swept-bridge-1.json')
reject=[r for r in source['rows'] if not r['passed']]
assert source['frameGridSha256']==grid_sha and source['shapesSha256']==sha(packed)
assert [r['indices'] for r in reject]==[[8,9],[9,10]]
assert [r['volume']['unresolvedIds'] for r in reject]==[[68229],[68229]]
assert all(r['distinct']['allNonadjacentPairsSeparatedByScreen'] and
           r['shared']['allSharedPairsSeparatedBeyondSharedFeature'] and
           all(k['allTriangleDepthIntervalsWithinGuard'] for k in r['bones'].values()) for r in reject)
tet_id=68229
tet=solid.tets[tet_id]
free_node,=tet[classes[tet]<0]
assert free_node==1284
def measured(z):
    q=z[tet]
    return float(np.linalg.det((q[1:]-q[:1]).T@solid.inverse[tet_id]))
frame=nodes[9].copy()
original=measured(frame)
q32=measured(frame.astype('f4').astype(float))
assert original>=.95 and q32<.95
gradient=[]
for a in range(3):
    q=frame.copy()
    q[free_node,a]+=1.
    gradient.append(measured(q)-original)
g=np.asarray(gradient)
target=.95030
nodes[9,free_node]+=(target-original)*g/(g@g)
repaired=measured(nodes[9].astype('f4').astype(float))
displacement=float(np.linalg.norm(nodes[9,free_node]-frame[free_node]))
assert displacement<.001 and repaired>=.9501 and np.array_equal(nodes[9,fixed],frame[fixed])
changed=np.flatnonzero(np.any(nodes[9]!=frame,axis=1))
assert changed.tolist()==[int(free_node)]
dat=items/'bridge-2050-repair.npz'
np.savez_compressed(dat,index=9,angle=20.5,nodes=nodes[9],faces=faces)
rows=[]
path=items/'bridge-2050-repair.json'
meta=dict(rows=rows,frameGridSha256=grid_sha,shapesSha256=sha(packed),fixedFrameSha256=sha(dat),
          repair=dict(frameIndex=9,angle=20.5,node=int(free_node),element=tet_id,beforeFloat64=original,
                      beforeFloat32=q32,afterFloat32=repaired,displacementMm=displacement),
          productAccepted=False,equilibriumCertified=False,direction='outbound')
print('EDGE_ROUNDING_REPAIR '+json.dumps(meta['repair']),flush=True)
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()

for i in (8,9):
    j=i+1
    a,b,x,y=poses[i],poses[j],nodes[i],nodes[j]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    rows.append(row)
    print('EDGE_BRIDGE_SWEEP '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        print('EDGE_BRIDGE_SWEEP_BONE '+json.dumps(dict(indices=[i,j],bone=key,
                   depthPass=result['allTriangleDepthIntervalsWithinGuard'],
                   sampled=result['maxObservedIncreaseMm'],unresolved=result['unresolvedCells'],
                   combined=result['combinedCertifiedUpperMm'])),flush=True)
        path.write_text(json.dumps(meta,indent=2)+'\n')
    row['passed']=bool(J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and
        shared['allSharedPairsSeparatedBeyondSharedFeature'] and
        all(d['allTriangleDepthIntervalsWithinGuard'] and d['combinedCertifiedUpperMm']<=.100 for d in row['bones'].values()))
    path.write_text(json.dumps(meta,indent=2)+'\n')
meta['allAssignedIntervalsPassed']=len(rows)==2 and all(r['passed'] for r in rows)
path.write_text(json.dumps(meta,indent=2)+'\n')
print('EDGE_BRIDGE_SWEEP_SUMMARY '+json.dumps(dict(angles=[20,21],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)
