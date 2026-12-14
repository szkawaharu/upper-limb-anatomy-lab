"""Independent whole-surface check of the persistent-region candidate."""
from pathlib import Path
import hashlib,json,numpy as np,trimesh
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from material_pose import boundary_targets,material_to_world

root=Path('test-results');out=root/'persistent-contact';out.mkdir(exist_ok=True)
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
z=root/'wide'/'diagnostic-passage.npz'
meta=read(z.parent/'passage.json')
assert not meta['releaseEligible'] and meta['angles']==np.arange(85.,90.01,.5).tolist()
assert all(y['distinct']==y['shared']==0 for y in meta['fit'])
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as c:
    rest=c['nodes'];faces=c['sourceFaces'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
    scale=float(c['worldUnitsPerMm']);center=c['centerWorld'];n=len(c['sourcePoints'])
with np.load(z,allow_pickle=False) as p:
    assert p['angles'].tolist()==meta['angles'] and np.array_equal(p['faces'],faces) and p['nodes'].dtype==np.dtype('float32')
    nodes=p['nodes'].astype(float)
trial=root/'wide'/'persistent-active-static-samples.npz'
assert sha(z)=='633c365b893f3de896a7d9419f7598e9a712b4e0c0f1866d88277a9f4cd5c628'
assert sha(trial)=='f7b9d028c536926f3d73fcc2d3547235261e17be9226e94fa87709f01225bc0c'
with np.load(trial,allow_pickle=False) as p:
    assert p['angles'].tolist()==meta['angles'] and np.array_equal(p['faces'],faces)
    assert p['nodes'].dtype==np.dtype('float32') and p['nodes'].shape==nodes.shape
    nodes=p['nodes'].astype(float)
g=root/'rig'/'targets.json'
assert sha(g)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
poses=[p for p in read(g)['poses'] if p['elev'] in meta['angles']]
assert [p['elev'] for p in poses]==meta['angles']
for pose,v in zip(poses,nodes):
    assert pose['plane']==0 and np.array_equal(v[fixed],boundary_targets(rest,fixed,classes,pose,center,scale).astype('f4'))
directions=([(k,k+1) for k in range(10)]+[(k+1,k) for k in reversed(range(10))])
geometry=[]
for i,j in directions:
    separated=screen_linear_motion(nodes[i],nodes[j],faces)
    shared=audit_shared_motion(nodes[i],nodes[j],faces)
    row=dict(angles=[meta['angles'][i],meta['angles'][j]],distinct=separated['unresolvedCount'],
        shared=sum(v['unresolvedCount'] for v in shared['groups']),
        distinctDetails=separated['unresolved'][:10],
        sharedDetails=[v['unresolved'][:10] for v in shared['groups']])
    geometry.append(row)
    print('REGION_SURFACE '+json.dumps(row,allow_nan=False),flush=True)
(out/'surface.json').write_text(json.dumps(geometry,indent=2,allow_nan=False)+'\\n')
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
world=[material_to_world(v[:n],p,center,scale) for v,p in zip(nodes,poses)]
results=[]
for key,label,file,digest in [('b','clavicle','FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
                 ('scapula','scapula','FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')]:
    path=Path('/tmp/upper-limb-atlas')/file
    assert sha(path)==digest
    bone=trimesh.load_mesh(path,process=True)
    assert bone.is_watertight and bone.is_winding_consistent
    bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
    def signed(q):
        lo,hi=bone.bounds
        box=np.linalg.norm(np.maximum(np.maximum(lo-q,q-hi),0),axis=1)
        value=-box
        inside=np.flatnonzero(box==0)
        for i in range(0,len(inside),128):
            ii=inside[i:i+128]
            _,dist,_=trimesh.proximity.closest_point(bone,q[ii])
            value[ii]=np.where(bone.contains(q[ii]),dist,-dist)
        return value
    rig=read(root/'rig'/f'85-90-{label}.json')
    assert rig['bone']==label and rig['gridSha256']==sha(g)
    assert rig['quaternionAndFieldFloatingPointExact'] is False
    for (i,j) in directions:
        b0,b1=poses[i][key],poses[j][key]
        assert b0['rest']==b1['rest']
        x,y=poses[i]['index'],poses[j]['index']
        assert rig['poses'][str(x)]==b0 and rig['poses'][str(y)]==b1
        [rec]=[v for v in rig['rows'] if (v['fromIndex'],v['toIndex'])==tuple(sorted((x,y)))]
        bound=float(rec['pointBoundMm'])
        assert 0<=rec['sampleMaxMm']<=bound<.05
        reserve=float(np.ceil(bound*1000)/1000)
        to_mm=lambda local:(local+np.asarray(b0['rest'])-center)/scale
        val=screen_triangle_depth(rest[faces],world[i][faces],world[j][faces],
            b0['q'],b1['q'],b0['p'],b1['p'],scale,to_mm,signed,tolerance=.100-reserve,
            max_cells=2000000,relative_bound=True)
        passing=val['allTriangleDepthIntervalsWithinGuard']
        row=dict(bone=label,angles=[poses[i]['elev'],poses[j]['elev']],passed=passing,reserveMm=reserve,
           combinedMm=float(val['maxCertifiedUpperIncreaseMm']+reserve) if passing else None,
           sampledMm=val['maxObservedIncreaseMm'],unresolved=val['unresolvedCells'])
        results.append(row)
        print('WIDE_CONTACT '+json.dumps(row,allow_nan=False),flush=True)
        (out/'wide-contact.json').write_text(json.dumps(dict(rows=results,sourceSha256=sha(z),candidateSha256=sha(trial),rigSha256=sha(g),releaseEligible=False),indent=2,allow_nan=False)+'\n')
summary=dict(rows=results,geometry=geometry,allSurfacePairsCleared=all(v['distinct']==v['shared']==0 for v in geometry),allAssignedBoneIntervalsPassed=len(results)==40 and all(r['passed'] and r['combinedMm']<=.100 for r in results),
             sourceSha256=sha(z),candidateSha256=sha(trial),rigSha256=sha(g),releaseEligible=False,volumeCertified=False)
(out/'wide-contact.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print('WIDE_CONTACT_SUMMARY '+str(summary['allAssignedBoneIntervalsPassed']),flush=True)
