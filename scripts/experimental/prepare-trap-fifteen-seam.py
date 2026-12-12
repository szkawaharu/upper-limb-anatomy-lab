"""Replay the exact archived pair at the old trial limit; no web publish."""
import json,hashlib
from pathlib import Path
import numpy as np
from material_pose import material_to_world,boundary_targets
from linear_volume_band import certify
from volumetric_reference import Solid
r=Path('test-results')
read=lambda p:json.loads(p.read_text())
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
c=np.load(r/'pilot/reference/cage.npz',allow_pickle=False)
faces=c['sourceFaces'];scale=float(c['worldUnitsPerMm']);center=c['centerWorld']
n=len(c['sourcePoints']);assert n==23187 and scale==.00555 and len(faces)==46402
rest=c['nodes']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
sha15='5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040'
folder=r/'fifteen'
[sp]=[path for path in folder.rglob('*.npz') if digest(path)==sha15]
quarter=r/'quarter'
rep=read(quarter/'report.json')
assert rep['lastAcceptedDeg']==15.25
[rec]=[q for q in rep['rows'] if q['elev']==15.25 and q['passed'] is True]
qp=quarter/rec['file']
assert qp.parent==quarter and digest(qp)==rec['sha256']
grid=quarter/'targets.json'
assert digest(grid)=='c5008834ba4547ee505d83840ab4718a889612bba4c2278472fe4578d627ad9c'
ps={a['elev']:a for a in read(grid)['poses']}
blocks=[]
for angle,file in [(15.,sp),(15.25,qp)]:
    with np.load(file,allow_pickle=False) as f:
        assert np.array_equal(faces,f['faces'])
        z=f['nodes'].copy()
    expected=boundary_targets(rest,fixed,classes,ps[angle],center,scale)
    err=float(np.linalg.norm(z[fixed]-expected,axis=1).max())
    assert err<1e-8,err
    blocks.append(z.astype('f4').astype('f8'))
def F(z):return solid.edges(z)@solid.inverse
v=certify(F(blocks[0]),F(blocks[1]))
log=dict(angles=[15,15.25],f32VolumeFailures=v['unresolvedCount'],allVolumeWithinBand=v['allElementsWithinGuard'],
         maxSavedNodeTravelMm=float(np.linalg.norm(blocks[0]-blocks[1],axis=1).max()),continuousVisualOrContactPassed=False)
print('FIFTEEN_SEAM_GEOMETRY '+json.dumps(log),flush=True)
(r/'edge-frames').mkdir(exist_ok=True)
(r/'edge-frames/fifteen-seam-geometry.json').write_text(json.dumps(log,indent=2))
seq=[]
for i,(angle,z) in enumerate(zip((15,15.25),blocks)):
    world=material_to_world(z[:n],ps[angle],center,scale)
    d=dict(angle=angle,id=f'seam-{i}',branch='archived',sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
    seq.append(d)
    (r/f"trajectory-{d['id']}.json").write_text(json.dumps({**d,'pts':world.tolist(),'faces':faces.ravel().tolist()},separators=(',',':')))
(r/'trajectory.json').write_text(json.dumps(seq))
