"""Independent whole-surface check of the persistent-region candidate."""
from pathlib import Path
import hashlib,json,numpy as np,trimesh
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from material_pose import boundary_targets,material_to_world

root=Path('test-results');out=root/'midrange-contact';out.mkdir(exist_ok=True)
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
trial=root/'anchor'/'41-45-outbound-patched.npz'
mid=root/'new'/'wide'/'midrange-audit'/'midrange-exact-mass-trial.npz'
assert sha(trial)=='7b32ffb377748030e434f535647bebdc64543ea0849e8fbd39f568fe77d2a940'
assert sha(mid)=='fffe384860ce983c95b21bf3a82cdd95e746ba9c33f232c5ae7888a68ca22cb1'
record=read(trial.parent/'swept-45-patch.json')
assert record['allAssignedIntervalsPassed'] and record['shapesSha256']==sha(trial)
assert record['rows'][0]['indices']==[7,8]
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as c:
    rest=c['nodes'];faces=c['sourceFaces'];tets=c['tets'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
    scale=float(c['worldUnitsPerMm']);center=c['centerWorld'];n=len(c['sourcePoints'])
angles=[44.5,45.]
with np.load(trial,allow_pickle=False) as p,np.load(mid,allow_pickle=False) as m:
    assert p['angles'][-2:].tolist()==angles and m['angles'].tolist()==[45,46,47,48]
    assert np.array_equal(p['faces'],faces) and np.array_equal(m['faces'],faces)
    nodes=p['nodes'][-2:].astype('f4').astype(float)
    assert np.array_equal(nodes[1,:n],m['nodes'][0,:n].astype(float))
mat=lambda x:(x[tets[:,1:]]-x[tets[:,:1]]).swapaxes(1,2)
det=np.linalg.det(mat(rest))
assert len(det)==80265 and np.min(det)>0
scale_v=np.cbrt(det)[:,None,None]
vol=[]
for i,j in [(0,1),(1,0)]:
    q=certify(mat(nodes[i])/scale_v,mat(nodes[j])/scale_v,lower=.95,upper=1.05)
    assert q['unresolvedCount']==0
    vol.append(dict(angles=[angles[i],angles[j]],bounds=q['certifiedBounds']))
artifact=out/'rounded-low-join.npz'
np.savez_compressed(artifact,nodes=nodes.astype('f4'),angles=angles,faces=faces)
assert sha(artifact)=='0f53871c11735393d729861241fb4b916e633ae47eaf279115b9d074f89ca766'
g=root/'rig'/'targets.json'
assert sha(g)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
poses=[p for p in read(g)['poses'] if p['elev'] in angles]
assert [p['elev'] for p in poses]==angles
for pose,v in zip(poses,nodes):
    assert pose['plane']==0 and np.array_equal(v[fixed],boundary_targets(rest,fixed,classes,pose,center,scale).astype('f4'))
directions=[(0,1),(1,0)]
geometry=[]
for i,j in directions:
    row=screen_linear_motion(nodes[i],nodes[j],faces)
    h=audit_shared_motion(nodes[i],nodes[j],faces)
    geometry.append(dict(angles=[angles[i],angles[j]],distinct=row['unresolvedCount'],shared=sum(q['unresolvedCount'] for q in h['groups'])))
assert all(x['distinct']==x['shared']==0 for x in geometry),geometry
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
    rig=read(root/'rig'/f'445-45-{label}.json')
    assert rig['bone']==label and rig['gridSha256']==sha(g)
    assert rig['quaternionAndFieldFloatingPointExact'] is False and len(rig['rows'])==120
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
        (out/'wide-contact.json').write_text(json.dumps(dict(rows=results,candidateSha256=sha(trial),rigSha256=sha(g),releaseEligible=False),indent=2,allow_nan=False)+'\n')
summary=dict(rows=results,geometry=geometry,volume=vol,joinBitExactSkin=True,roundedLowerSha256=sha(artifact),midrangeSha256=sha(mid),allSurfacePairsCleared=all(v['distinct']==v['shared']==0 for v in geometry),allAssignedBoneIntervalsPassed=len(results)==4 and all(r['passed'] and r['combinedMm']<=.100 for r in results),
             candidateSha256=sha(trial),rigSha256=sha(g),releaseEligible=False,volumeCertified=False)
(out/'wide-contact.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print('WIDE_CONTACT_SUMMARY '+str(summary['allAssignedBoneIntervalsPassed']),flush=True)
