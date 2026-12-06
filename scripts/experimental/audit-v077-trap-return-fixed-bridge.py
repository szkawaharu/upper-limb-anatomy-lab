"""Verify the diagnostic fixed-9-degree bridge; this is not an equilibrium solve."""
import os,json,hashlib
from pathlib import Path
import numpy as np
import trimesh
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
from volumetric_reference import Solid
from material_pose import boundary_targets
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
base=Path('test-results')
out=base/'join-audit';out.mkdir(parents=True,exist_ok=True)
def frame(d,elev,index,expected):
    r=json.loads((d/'report.json').read_text())
    e,=[a for a in r['rows'] if a['index']==index]
    p=d/e['file']
    assert p.parent==d and sha(p)==e['sha256']==expected and e['passed'] and e['elev']==elev
    with np.load(p,allow_pickle=False) as a:
        assert int(a['index'])==index
        return {k:a[k] for k in ('rest','nodes','tets','fixed','center','classes','faces')}
tight=base/'tight';signed_mid=base/'mid'/'join-midpoint.npz'
a=frame(tight,9,6,'69999547eee149bddd5bc000007a31647a1b3831c45f654fa46bc9f566a0c432')
b=frame(base/'seed',9,96,'b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3')
for k in a.keys()-{'nodes'}:assert np.array_equal(a[k],b[k]),k
meta=json.loads((base/'mid'/'join-midpoint.json').read_text());assert meta['geometryFeasible'] and not meta['productAccepted']
with np.load(signed_mid,allow_pickle=False) as z: m=z['nodes']
x,y=a['nodes'],b['nodes']
assert m.shape==x.shape and np.isfinite(m).all()
offset=np.linalg.norm(m-(x+y)*.5,axis=1)
assert offset.max()<.004 and np.isin(np.flatnonzero(offset>1e-10),a['tets'][34375]).all()
rest,faces,center,classes=a['rest'],a['faces'],a['center'],a['classes']
solid=Solid(rest,a['tets'],a['fixed'])
targets=tight/'targets.json'; r=json.loads((tight/'report.json').read_text())
assert sha(targets)==r['frameGridSha256'] and r['completed'] and not r['join9']['passed']
grid=json.loads(targets.read_text())
pose=grid['poses'][-1];assert pose['elev']==9
scale=grid['worldUnitsPerMm']
pins=boundary_targets(rest,solid.fixed,classes,pose,center,scale)
for v in (x,m,y):assert np.linalg.norm(v[solid.fixed]-pins,axis=1).max()<1e-9
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
assert cal['scale']==scale
bone_key=os.environ['QA_BONE']
filename,expected={'b':('FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
 'scapula':('FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')}[bone_key]
path=Path('/tmp/upper-limb-atlas')/filename;assert sha(path)==expected
bone=trimesh.load_mesh(path,process=True);assert bone.is_watertight and bone.is_winding_consistent
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
def signed_query(v):
    lo,hi=bone.bounds
    box=np.linalg.norm(np.maximum(np.maximum(lo-v,v-hi),0),axis=1)
    signed=-box
    ids=np.flatnonzero(box==0)
    for k in range(0,len(ids),128):
        use=ids[k:k+128]
        _,d,_=trimesh.proximity.closest_point(bone,v[use])
        signed[use]=np.where(bone.contains(v[use]),d,-d)
    return signed
synthetic()
n=int(faces.max()+1)
assert n==23187 and len(faces)==46402
nodes=[v.astype(np.float32).astype(float) for v in (x,m,y)]
ba=pose[bone_key]
to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
rows=[]
for i,(s,t) in enumerate(zip(nodes,nodes[1:])):
    result=screen_triangle_depth(rest[:n][faces],(s[:n]*scale+center)[faces],(t[:n]*scale+center)[faces],
        ba['q'],ba['q'],ba['p'],ba['p'],scale,to_mm,signed_query,tolerance=.1,max_cells=2000000,relative_bound=True)
    j=certify(solid.edges(s)@solid.inverse,solid.edges(t)@solid.inverse)
    distinct=screen_linear_motion(s[:n],t[:n],faces)
    shared=audit_shared_motion(s[:n],t[:n],faces)
    row=dict(segment=i,bone=bone_key,boneDepth=result,volume=j,distinct=distinct,shared=shared,
        passed=bool(result['allTriangleDepthIntervalsWithinGuard'] and j['allElementsWithinGuard'] and
                    distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature']))
    rows.append(row)
    print('V077_JOIN_BRIDGE '+json.dumps(dict(segment=i,bone=bone_key,passed=row['passed'],
       upperDepthMm=result['maxCertifiedUpperIncreaseMm'],boneViolations=result['violationTriangles'],
       boneUnresolved=result['unresolvedTriangles'],volumeUnresolved=j['unresolvedCount'],
       distinctUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
(out/'fixed-bridge.json').write_text(json.dumps(dict(poseDegrees=9,branch='diagnostic-fixed-pose',
   midpointSha256=sha(signed_mid),equilibriumChecked=False,productAccepted=False,rows=rows),indent=2)+'\n')
if not all(r['passed'] for r in rows):raise SystemExit(2)
