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
poses=rd(g)['poses'][30:38]
angles=[q['elev'] for q in poses]
assert angles==[45+i/2 for i in range(8)]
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
def block(p):
    with np.load(p,allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'][:8],angles)
        return z['nodes'][:8,:23187].copy()
old=block(pb); new=block(pa)
assert old[0].tobytes()==new[0].tobytes()
seq=[]
for label,frames in [('control',old),('relief',new)]:
    for i,(z,pose) in enumerate(zip(frames,poses)):
        world=material_to_world(z.astype('f4').astype(float),pose,center,scale)
        assert np.isfinite(world).all()
        q=dict(id=f'{label}-{i}',angle=pose['elev'],branch=label,sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
        seq.append(q)
        (r/f"trajectory-{q['id']}.json").write_text(json.dumps({**q,'pts':world.tolist(),'faces':faces.ravel().tolist()},separators=(',',':')))
assert seq[0]['sha256']==seq[8]['sha256']
(r/'trajectory.json').write_text(json.dumps(seq))
