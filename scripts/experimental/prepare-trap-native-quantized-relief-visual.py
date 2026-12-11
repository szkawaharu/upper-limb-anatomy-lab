"""Prepare pinned ordinary-render frames for old and early-relief paths."""
import json,hashlib
from pathlib import Path
import numpy as np
from material_pose import material_to_world
r=Path('test-results')
rd=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
g=r/'wide-rig/targets.json'
assert sha(g)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
g2=r/'quarter-rig/targets.json'
assert sha(g2)=='be5c21145a878cd3978327de6cb6fffaba002546eb7af6ed026849c65346b871'
p=rd(g)['poses'];q=rd(g2)['poses']
assert all(p[38][k]==q[16][k] for k in ('a','b','scapula','elev'))
poses=[p[30],p[37]]+q[16:23]
angles=[z['elev'] for z in poses]
assert angles==[45,48.5,49,49.25,49.5,49.75,50,50.25,50.5]
idx=[0]+list(range(7,15))
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as c:
    faces=c['sourceFaces']; center=c['centerWorld']; scale=float(c['worldUnitsPerMm'])
a=rd(r/'early/wide-study.json')
b=rd(r/'control/wide-study.json')
v=rd(r/'checked/swept-45-to-485-early-relief.json')
pa=r/'early'/a['file']; pb=r/'control'/b['file']
assert pa.name=='45-50-shoulder-relief-path.npz' and pb.name=='45-56-isochoric-strain.npz'
assert sha(pa)==a['sha256']==v['shapesSha256'] and v['allAssignedIntervalsPassed']
assert sha(pb)==b['sha256']==a['inheritedShapeSha256']
assert v['frameGridSha256']==sha(g)
late=rd(r/'quantized/wide-study.json')
latecheck=rd(r/'quantized-cert/swept-485-to-505-quantized-relief.json')
pl=r/'quantized'/late['file']
assert pl.name=='45-51-quantized-relief-path.npz' and late['lastDegree']==50.5
assert sha(pl)==late['sha256']==latecheck['shapesSha256'] and latecheck['allAssignedIntervalsPassed']
assert latecheck['frameGridSha256']==[sha(g),sha(g2)] and late['inheritedShapeSha256']==sha(pb)
with np.load(pl,allow_pickle=False) as z,np.load(pa,allow_pickle=False) as e:
    assert z['nodes'][:8].tobytes()==e['nodes'].tobytes()
def block(p):
    with np.load(p,allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'][idx],angles)
        return z['nodes'][idx,:23187].copy()
old=block(pb); new=block(pl)
assert old[0].tobytes()==new[0].tobytes()
seq=[]
for label,frames in [('control',old),('relief',new)]:
    for i,(z,pose) in enumerate(zip(frames,poses)):
        world=material_to_world(z.astype('f4').astype(float),pose,center,scale)
        assert np.isfinite(world).all()
        q=dict(id=f'{label}-{i}',angle=pose['elev'],branch=label,sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
        seq.append(q)
        (r/f"trajectory-{q['id']}.json").write_text(json.dumps({**q,'pts':world.tolist(),'faces':faces.ravel().tolist()},separators=(',',':')))
assert seq[0]['sha256']==seq[9]['sha256']
(r/'trajectory.json').write_text(json.dumps(seq))
