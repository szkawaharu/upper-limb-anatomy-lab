
"""Render independently checked selective relief against exact control knots."""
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
angles=[p['elev'] for p in poses]
assert angles==[45+i/2 for i in range(8)]
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as c:
    faces=c['sourceFaces']; center=c['centerWorld']; scale=float(c['worldUnitsPerMm'])
    fixed=np.flatnonzero(c['classes']>=0)
a=rd(r/'early/wide-study.json')
base=r/'early'/a['file']
audit=rd(r/'audited/swept-selective-headroom.json')
assert sha(base)==a['sha256']==audit['controlShapesSha256']
assert audit['frameGridSha256']==sha(g) and audit['allAssignedIntervalsPassed']
assert [q['angles'] for q in audit['rows']]==[[45,45.5],[45.5,46],[47.5,48],[48,48.5]]
with np.load(base,allow_pickle=False) as z:
    assert np.array_equal(z['angles'],angles) and np.array_equal(z['faces'],faces)
    old=z['nodes'].astype('f8')
new=old.copy()
for i in [1,6]:
    f=r/'selective'/f'selective-knot-{float(angles[i])}-0.25.npz'
    assert sha(f)==audit['candidateSha256'][f.name]
    with np.load(f,allow_pickle=False) as z:
        assert np.array_equal(z['angles'],angles[i-1:i+2])
        assert np.array_equal(z['nodes'][[0,2]],old[[i-1,i+1]])
        assert np.array_equal(z['nodes'][1,fixed],old[i,fixed])
        new[i]=z['nodes'][1]
seq=[]
for label,series in [('control',old),('relief',new)]:
    for i,(z,p) in enumerate(zip(series,poses)):
        f=z[:23187].astype('f4').astype(float)
        world=material_to_world(f,p,center,scale)
        assert np.isfinite(world).all()
        q=dict(id=f'{label}-{i}',angle=p['elev'],branch=label,
               sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
        seq.append(q)
        (r/f"trajectory-{q['id']}.json").write_text(json.dumps({**q,'pts':world.tolist(),'faces':faces.ravel().tolist()},separators=(',',':')))
assert all((seq[i]['sha256']==seq[i+len(old)]['sha256'])==(i not in [1,6]) for i in range(len(old)))
(r/'trajectory.json').write_text(json.dumps(seq))
