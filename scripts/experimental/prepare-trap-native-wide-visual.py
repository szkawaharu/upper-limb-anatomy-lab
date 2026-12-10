"""Size-bounded playback inputs, copied only into the test renderer."""
import json,hashlib
from pathlib import Path
import numpy as np
from material_pose import material_to_world
r=Path('test-results')
rd=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
grid=r/'wide-rig/targets.json'
gs='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
assert sha(grid)==gs
poses=rd(grid)['poses'][:23]
deg=[q['elev'] for q in poses]
assert deg==[30+i/2 for i in range(23)]
v=rd(r/'previous/wide-study.json')
assert v['gridSha256']==gs
rec,=[x for x in v['variants'] if x['mode']=='strain-aware']
assert rec['lastDegree']==41 and all(x['canSeedNextDiagnostic'] for x in rec['rows'][:-1])
packed=r/'previous'/rec['file']
assert packed.parent==r/'previous' and sha(packed)==rec['sha256']
o=r/'outbound/bridge-16-30-outbound.npz'
assert sha(o)==v['startSha256']=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    faces=cage['sourceFaces']; center=cage['centerWorld']; scale=float(cage['worldUnitsPerMm'])
with np.load(packed,allow_pickle=False) as z, np.load(o,allow_pickle=False) as out:
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'],deg)
    assert np.array_equal(z['nodes'][0],out['nodes'][-1])
    nodes=z['nodes'][:,:23187].astype('f4').astype(float)
assert len(faces)==46402 and len(nodes[0])==23187 and scale==.00555
seq=[]
top=faces.ravel().tolist()
for i,elev in enumerate((30,32,34,36,38,41)):
    index=deg.index(elev)
    world=material_to_world(nodes[index],poses[index],center,scale)
    assert np.isfinite(world).all()
    key=f'wide-{i}'
    m=dict(id=key,angle=elev,sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
    seq.append(m)
    (r/f'trajectory-{key}.json').write_text(json.dumps({**m,'pts':world.tolist(),'faces':top},separators=(',',':')))
(r/'trajectory.json').write_text(json.dumps(seq))
