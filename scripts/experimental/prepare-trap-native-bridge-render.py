"""Expose exact saved bridge shapes only to the matched browser tests."""
import hashlib,json
from pathlib import Path
import numpy as np
from material_pose import material_to_world
root=Path('test-results')
read=lambda p:json.loads(p.read_text())
rig=root/'rig-bound/targets.json'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
grid_sha='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
assert sha(rig)==grid_sha
grid=read(rig)
s=root/'covered'
data=read(s/'bridge-report.json')
assert data['frameGridSha256']==grid_sha and data['lastDegree']==30
assert sha(s/'bridge-shapes.npz')==data['shapesSha256']
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as c:
    faces=c['sourceFaces']; center=c['centerWorld']; scale=float(c['worldUnitsPerMm'])
with np.load(s/'bridge-shapes.npz',allow_pickle=False) as c:
    assert np.array_equal(faces,c['faces']); angles=c['angles']; nodes=c['nodes']
assert len(angles)==29 and nodes.shape[0]==29 and len(faces)==46402
for angle in (16,18,21,24,27,30):
    i,=np.flatnonzero(angles==angle)
    pose=grid['poses'][i]; assert pose['elev']==angle
    world=material_to_world(nodes[i,:23187].astype('f4').astype(float),pose,center,scale)
    digest=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest()
    out=dict(angle=angle,mode='chain',sha256=digest,pts=world.tolist(),faces=faces.ravel().tolist(),
             rig={k:pose[k] for k in ('a','b','scapula')})
    out['rig']['scale']=scale
    (root/f'candidate-{angle}.json').write_text(json.dumps(out,separators=(',',':')))
