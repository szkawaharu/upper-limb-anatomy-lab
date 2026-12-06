"""Probe whether static 9-degree equilibrium depends on the starting branch."""
import os,json,hashlib
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from local_band_continuation import solve_band
from actual_bone_contact import ActualBoneContact,atlas_bones
from material_pose import boundary_targets
from surface_crossing_screen import screen
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
root=Path('test-results')
label=os.environ['QA_START'];assert label in ('original','return','waypoint')
mid_root=root/'mid'
base=root/'tight'
def state(folder,index,expected):
    r=json.loads((folder/'report.json').read_text());row,=[x for x in r['rows'] if x['index']==index]
    p=folder/row['file']
    assert p.parent==folder and sha(p)==row['sha256']==expected and row['passed'] and row['elev']==9
    with np.load(p,allow_pickle=False) as a:
        assert int(a['index'])==index
        return {k:a[k] for k in ('nodes','rest','tets','faces','fixed','classes','center')}
x=state(root/'seed',96,'b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3')
r=state(base,6,'69999547eee149bddd5bc000007a31647a1b3831c45f654fa46bc9f566a0c432')
for k in x.keys()-{'nodes'}:assert np.array_equal(x[k],r[k]),k
c=np.load(root/'pilot/reference/cage.npz',allow_pickle=False)
s=np.load(root/'pilot/reference/conforming.npz',allow_pickle=False)
rest,T,fixed,classes,center,faces=(x[k] for k in ('rest','tets','fixed','classes','center','faces'))
for k,v in [('nodes',rest),('sourceFaces',faces),('classes',classes),('centerWorld',center)]:
    assert np.array_equal(c[k],v),k
n=len(c['sourcePoints']);assert np.array_equal(s['points'],rest[:n])
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights']);assert np.array_equal(solid.tets,T)
mid=mid_root/'join-midpoint.npz'
with np.load(mid,allow_pickle=False) as m: waypoint=m['nodes']
offset=np.linalg.norm(waypoint-(x['nodes']+r['nodes'])*.5,axis=1)
assert offset.max()<.004 and np.isin(np.flatnonzero(offset>1e-10),T[34375]).all()
a={'original':x['nodes'],'return':r['nodes'],'waypoint':waypoint}[label]
target=base/'targets.json'
assert sha(target)==json.loads((base/'report.json').read_text())['frameGridSha256']
grid=json.loads(target.read_text());pose=grid['poses'][-1]
scale=float(c['worldUnitsPerMm']);assert scale==grid['worldUnitsPerMm'] and pose['elev']==9
pins=boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.linalg.norm(a[fixed]-pins,axis=1).max()<1e-9
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be',
    'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
z,info=solve_band(solid,a,contact=contact,target=pose,stretch_strength=1000,
                  iterations=350,equilibrium_tolerance_mm=.0002)
assert not info['pathConstraintEnabled']
d=lambda v:np.linalg.norm(z[:n]-v[:n],axis=1)
ret=dict(start=label,converged=info['converged'],reason=info['reason'],
         midpointSha256=sha(mid),volumeGuard=info['volumeGuard'],
         solver=info,allContinuousGuardsChecked=False,productAccepted=False)
if info['converged']:
    crossings,_=screen(z[:n],faces)
    stored=z.astype(np.float32).astype(float)
    depth=contact.scan(stored,pose)[0]
    j=np.linalg.det(solid.edges(stored)@solid.inverse)
    ret.update(maxStartDeltaMm=float(d(a).max()),maxOriginalDeltaMm=float(d(x['nodes']).max()),
        maxReturnDeltaMm=float(d(r['nodes']).max()),probeVertex11020DeltaMm=float(d(x['nodes'])[11020]),
        surfaceCrossingCount=len(crossings),storedMaxDepthIncreaseMm=max(q['maxDepthIncreaseMm'] for q in depth),
        storedJRange=[float(j.min()),float(j.max())],pinErrorMm=float(np.linalg.norm(z[fixed]-pins,axis=1).max()))
    np.savez_compressed(root/'static9.npz',nodes=z)
print('V077_STATIC_BRANCH '+json.dumps({k:v for k,v in ret.items() if k!='solver'}),flush=True)
(root/'static9.json').write_text(json.dumps(ret,indent=2,allow_nan=False)+'\n')
