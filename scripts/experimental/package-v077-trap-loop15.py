"""Package only the audited 13->15->13° experimental path, not a render/release."""
from pathlib import Path
import json
import numpy as np
import trap15_audit_inputs as checked

p=Path('test-results/trap15-loop-input')
out=Path('test-results/trap15-loop-geometry')
out.mkdir(parents=True,exist_ok=True)
def report(key, name='report.json'):
    return json.loads((p/key/name).read_text())

forward, up=checked.entries(p/'anchor',p/'forward')
reverse, down=checked.return15_to14(p/'forward',p/'reverse')
reverse=checked.return15_retarget13(reverse,down,p/'reverse',p/'anchor')
assert up==[(0,2),(2,4),(4,6),(6,7),(7,8)]
assert down==[(i,i+1) for i in range(8)]
assert forward[0][1]['sha256']==reverse[-1][1]['sha256']==checked.SEED_SHA
assert forward[-1][1]['sha256']==reverse[0][1]['sha256']==checked.RETURN15_SEED
hashes={str(i):e['sha256'] for i,(_,e) in enumerate(reverse)}
for bone in ('b','scapula'):
    r=report(bone)
    assert r['allIntervalsPassed'] and not r['productAccepted'] and r['actualRigUpperBoundApplied']
    assert r['expectedIntervals']==[[7,8]] and r['snapshotSha256']==hashes
    assert r['sourceRuns']==[48148738717,48182411912,48297442641,47979225194,48302233990]
    part,=r['rows']
    assert part['passed'] and part['combinedCertifiedUpperMm']<=.1
    assert part['boneDepth']['triangles']==46402 and part['boneDepth']['violationTriangles']==part['boneDepth']['unresolvedTriangles']==0
t=report('tangent','trap-surface-bound-15.json')
row,=t['rows']
assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
assert (row['fromDeg'],row['toDeg'])==(13.25,13) and row['passed'] and row['faces']==46402
assert row['violations']==row['unresolved']==0 and .5<=row['minStretchLower']<=row['maxStretchUpper']<=2.
mesh=None
def snapshot(pair):
    global mesh
    folder,row=pair
    f=folder/row['file']
    assert f.parent==folder and checked.sha(f)==row['sha256']
    with np.load(f,allow_pickle=False) as a:
        assert int(a['index'])==row['index']
        keys=('rest','faces','tets','fixed','center','classes')
        if mesh is None: mesh={k:a[k].copy() for k in keys}
        assert all(np.array_equal(a[k],mesh[k]) for k in keys)
        n=int(mesh['faces'].max())+1
        v=np.asarray(a['nodes'][:n],dtype='<f4')
        assert np.isfinite(v).all() and v.shape==(23187,3)
        return v

up_pos=np.stack([snapshot(x) for x in forward])
down_pos=np.stack([snapshot(x) for x in reverse])
assert np.array_equal(up_pos[-1],down_pos[0]) and np.array_equal(down_pos[-1],up_pos[0])
faces=np.asarray(mesh['faces'],dtype='<u4')
assert faces.shape==(46402,3) and faces.max()<up_pos.shape[1]
def put(name,value):
    f=out/name
    value.tofile(f)
    assert np.array_equal(np.fromfile(f,dtype=value.dtype).reshape(value.shape),value)
    return dict(file=name,sha256=checked.sha(f),bytes=f.stat().st_size)
def lane(poses,frames,name):
    return dict(angles=[r['elev'] for _,r in frames],
                snapshotSha256=[r['sha256'] for _,r in frames],
                positions=put(name,poses))
m=dict(version=1,scope='right trap upper, elevation 13 to 15 to 13; all other angles zero',
       units='mm',productAccepted=False,ordinaryRendererVerified=False,
       vertices=up_pos.shape[1],triangles=len(faces),topology=put('triangles.u32le',faces),
       up=lane(up_pos,forward,'outbound.f32le'),down=lane(down_pos,reverse,'return.f32le'),
       evidenceRuns=[47979225194,48094261381,48131255719,48160514851,48191779804,48217416297,48240272151,48252699735,48266187161,48282012779,48292172650,48307805316])
assert m['up']['angles']==[13,13.5,14,14.5,14.75,15]
assert m['down']['angles']==[15,14.75,14.5,14.25,14,13.75,13.5,13.25,13]
(out/'manifest.json').write_text(json.dumps(m,allow_nan=False,indent=2)+'\n')
print('V077_TRAP_LOOP15_PACKAGE '+json.dumps(m),flush=True)
