"""Size-bounded playback inputs, copied only into the test renderer."""
import json,hashlib
from pathlib import Path
import numpy as np
from material_pose import material_to_world
r=Path('test-results')
rd=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
grid=r/'rig-bound/targets.json'
gs='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
assert sha(grid)==gs
poses=rd(grid)['poses']
v=rd(r/'closure/closure-report.json')
assert v['frameGridSha256']==gs
m,=[x for x in v['variants'] if x['label']=='early-quintic']
assert m['allSweptVolume'] and m['startExact'] and m['endExact']
o=r/'outbound/bridge-16-30-outbound.npz'; b=r/'closure'/m['file']
assert sha(o)==v['outboundSha256']=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
assert b.parent==r/'closure' and sha(b)==m['sha256']=='58bf35a9c570b6c29f516c1e726f9ca18b0168dcb2a3ae58cfd5d68e3c643743'
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    faces=cage['sourceFaces']; center=cage['centerWorld']; scale=float(cage['worldUnitsPerMm'])
def get(p,angles):
    with np.load(p,allow_pickle=False) as a:
        assert np.array_equal(a['faces'],faces) and np.array_equal(a['angles'],angles)
        return a['nodes'][:,:23187].astype('f4').astype(float)
deg=[q['elev'] for q in poses]
X=get(o,deg); Y=get(b,deg[::-1])[::-1]
assert np.array_equal(X[[0,-1]],Y[[0,-1]])
low=r/'short-return/volume-15875-return.npz'
assert sha(low)=='503b5b8fe31a4564db4d40643cc98b8b0c327026ae40abf0af65a801e0371eb6'
with np.load(low,allow_pickle=False) as a:
    L=a['nodes'][:23187].astype('f4').astype(float)
assert len(faces)==46402 and len(L)==23187 and scale==.00555
seq=[]
angles=(16,16.5,18,21,24,27,29,29.5,30)
top=faces.ravel().tolist()
for label,Z,steps in [('out',X,angles),('back',Y,angles[::-1]+(15.875,))]:
    for i,elev in enumerate(steps):
        if elev==15.875:
            p=poses[0]; z=L
        else:
            index=deg.index(elev); p=poses[index]; z=Z[index]
        world=material_to_world(z,p,center,scale)
        assert np.isfinite(world).all()
        key=f'{label}-{i}'
        m=dict(id=key,angle=elev,branch=label,sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
        seq.append(m)
        (r/f'trajectory-{key}.json').write_text(json.dumps({**m,'pts':world.tolist(),'faces':top},separators=(',',':')))
assert seq[8]['sha256']==seq[9]['sha256']
(r/'trajectory.json').write_text(json.dumps(seq))
