"""Prepare an isolated screenshot comparison; this fixture is not a release."""
from pathlib import Path
import hashlib,json
import numpy as np
from material_pose import material_to_world,boundary_targets
from volumetric_reference import Solid
r=Path('test-results')
d=r/'regional-transport'
e=json.loads((d/'structural-transport.json').read_text())
assert e['releaseEligible'] is False and e['seam45Exact']
q=[a for a in e['rows'] if a['degree']==90 and 'nonAdjacentPairsUnresolvedAt90' in a]
assert len(q)==1 and q[0]['method']=='distanceSmooth' and q[0]['inverted']==14
c=np.load(r/'pilot/reference/cage.npz',allow_pickle=False)
rest=c['nodes']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
faces=c['sourceFaces'];scale=float(c['worldUnitsPerMm']);center=c['centerWorld']
wide=r/'wide-rig/targets.json'
assert hashlib.sha256(wide.read_bytes()).hexdigest()==e['rigSha256']=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
[pose]=[x for x in json.loads(wide.read_text())['poses'] if x['elev']==90]
with np.load(d/'90-diagnostic-only.npz',allow_pickle=False) as f:
    assert np.array_equal(f['angles'],[45,90]) and np.array_equal(faces,f['faces'])
    base,candidate=f['nodes']
p=boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.array_equal(candidate[fixed],p)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
control=solid.predict_boundary(base,p)
seq=[]
for label,z in [('elastic',control),('regional',candidate)]:
    world=material_to_world(z[:len(c['sourcePoints'])],pose,center,scale)
    q=dict(id=label,angle=90,branch=label,sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
    seq.append(q)
    (r/f"trajectory-{label}.json").write_text(json.dumps({**q,'pts':world.tolist(),'faces':faces.ravel().tolist()},separators=(',',':')))
(r/'trajectory.json').write_text(json.dumps(seq))
