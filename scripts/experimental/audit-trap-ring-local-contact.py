"""Compare an isolated 90-degree ring change against both bone surfaces."""
from pathlib import Path
import hashlib,json,sys,numpy as np,trimesh
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from material_pose import boundary_targets,material_to_world

root=Path('test-results');out=root/'ring-contact';out.mkdir(exist_ok=True)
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
g=root/'rig'/'targets.json'
assert sha(g)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
[pose]=[p for p in read(g)['poses'] if p['elev']==90 and p['plane']==0]
seed=nodes[-1]
neighbor_trial=sys.argv[1:]==['--neighbor-trial']
region_trial=sys.argv[1:]==['--refined-region']
assert region_trial or neighbor_trial or not sys.argv[1:]
if region_trial:
    accepted=root/'wide'/'ring-21-static-only.npz'
    assert sha(accepted)=='c7df8749502ff842e4d7e93fad9a0021c8731e31659d697a46ff5117ddca3170'
    with np.load(accepted,allow_pickle=False) as c:
        assert float(c['angle'])==90 and np.array_equal(c['faces'],faces)
        seed=c['nodes'].astype(float)
trial=root/'wide'/('ring-refined-static-only.npz' if region_trial else ('ring-21-static-only.npz' if neighbor_trial else 'ring-local-static-only.npz'))
with np.load(trial,allow_pickle=False) as c:
    assert float(c['angle'])==90 and np.array_equal(c['faces'],faces)
    candidate=c['nodes'].astype(float)
changed=np.flatnonzero(np.any(candidate!=seed,axis=1))
assert sorted(changed.tolist())==[2079, 2106, 2345, 2347, 2350, 2353, 2363, 2364, 2365, 2366, 2367, 2368, 2369, 2371, 2372, 2373, 2375, 2376, 2384, 2639, 2642, 2643, 2655, 2656, 2657, 2658, 2659, 2660, 2661, 2662, 2663, 2664, 2667, 2668, 2670, 2680, 2688, 2956, 2957, 2961, 2962, 23192, 23556, 24457, 25424] if region_trial else sorted(changed.tolist())==([2363, 2365, 2368, 2369, 2371, 2372, 2639, 2643, 2656, 2657, 2658, 2659, 2660, 2662, 2663, 2664, 2667, 2668, 2670, 24457, 25424] if neighbor_trial else [2369,2662,2663,2664])
for v in (seed,candidate):
    assert pose['plane']==0 and np.array_equal(v[fixed],boundary_targets(rest,fixed,classes,pose,center,scale).astype('f4'))
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
world=[material_to_world(v[:n],pose,center,scale) for v in (seed,candidate)]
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
    b=pose[key]
    restore=lambda local:(local+np.asarray(b['rest'])-center)/scale
    val=screen_triangle_depth(rest[faces],world[0][faces],world[1][faces],
        b['q'],b['q'],b['p'],b['p'],scale,restore,signed,tolerance=.100,relative_bound=True)
    results.append(dict(bone=label,passed=val['allTriangleDepthIntervalsWithinGuard'],
        upperMm=val['maxCertifiedUpperIncreaseMm'] if val['allTriangleDepthIntervalsWithinGuard'] else None,observedMm=val['maxObservedIncreaseMm'],
        unresolved=val['unresolvedCells']))
record=dict(seedSha256=sha(accepted if region_trial else z),candidateSha256=sha(trial),rows=results,
    bothPassed=all(r['passed'] for r in results),releaseEligible=False)
(out/('ring-refined-contact.json' if region_trial else ('ring-21-contact.json' if neighbor_trial else 'ring-contact.json'))).write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
print(json.dumps(record,allow_nan=False),flush=True)
