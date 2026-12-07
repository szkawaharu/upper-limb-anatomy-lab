"""Recheck full contact along the two-sided equilibrium candidate."""
import hashlib,json,os
from pathlib import Path
import numpy as np
import trimesh
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic as bone_synthetic
from volumetric_reference import Solid
from material_pose import boundary_targets
from linear_volume_band import certify, synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
synthetic()
root=Path('test-results')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(folder,index,degree,digest):
    folder=root/folder
    row,=[a for a in json.loads((folder/'report.json').read_text())['rows'] if a['index']==index]
    p=folder/row['file']
    assert p.parent==folder and row['passed'] and row['elev']==degree and sha(p)==row['sha256']==digest
    with np.load(p,allow_pickle=False) as z:
        assert int(z['index'])==index
        return {k:z[k] for k in ('rest','faces','fixed','tets','nodes','center','classes')}
a=read('seed',92,8.625,'b586ba0e1286a0c5c74202568d1800c50c56c9c6920e4a9066f870a714ca5827')
b=read('seed',96,9,'b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3')
c=read('forward',1,9.1875,'fb39e2fe946c0b1fbd20b626126515e2c5deb23649edea48990dbed6737e5e88')
for x in (a,c):
    for k in b.keys()-{'nodes'}:assert np.array_equal(b[k],x[k]),k
p=root/'static'/'static9.npz'
rep=json.loads(p.with_suffix('.json').read_text())
assert rep['converged'] and not rep['productAccepted'] and rep['start']=='return'
with np.load(p,allow_pickle=False) as z: s=z['nodes']
rest,t,faces,fixed=(b[k] for k in ('rest','tets','faces','fixed'))
n=int(faces.max()+1);assert n==23187 and len(t)==80265
np.testing.assert_allclose(np.linalg.norm(s[:n]-b['nodes'][:n],axis=1).max(),rep['maxOriginalDeltaMm'],atol=1e-12,rtol=0)
g=json.loads((root/'moving-targets.json').read_text())
assert [q['elev'] for q in g['poses']]==[8.625,8.8125,9,9.09375,9.1875]
original=json.loads((root/'forward'/'targets.json').read_text())['poses']
for i,j in ((2,0),(4,1)):
    assert {k:v for k,v in g['poses'][i].items() if k!='index'}=={k:v for k,v in original[j].items() if k!='index'}
pose={v['elev']:v for v in g['poses']}
scale=g['scale']
pilot=np.load(root/'pilot/reference/cage.npz',allow_pickle=False)
assert np.array_equal(pilot['nodes'],rest) and scale==float(pilot['worldUnitsPerMm'])
solid=Solid(rest,pilot['tets'],fixed,element_weights=pilot['weights'])
assert np.array_equal(solid.tets,t)
pins=lambda deg:boundary_targets(rest,fixed,b['classes'],pose[deg],b['center'],scale)
for deg,x in ((8.625,a['nodes']),(9,s),(9.1875,c['nodes'])):
    assert np.linalg.norm(x[fixed]-pins(deg),axis=1).max()<1e-9
artifact=root/'waypoints'
geom=json.loads((artifact/'moving-waypoints.json').read_text())
assert geom['static9Sha256']==sha(p) and not geom['productAccepted']
nodes={0:a['nodes'],2:s,4:c['nodes']}
hashes={}
for i,label in ((1,'into9'),(3,'out9')):
    assert geom['cases'][label]['geometryPassed']
    f=artifact/f'moving-{label}.npz'
    r=root/f'settled-{label}'
    settled=json.loads((r/'report.json').read_text())['summary']
    assert settled['case']==label and settled['settled'] and settled['solverExplicitPathSides']==2
    assert settled['waypointSha256']==sha(f) and all(q['passed'] for q in settled['swept'])
    assert settled['staticCrossingCount']==0 and settled['maxVertexDepthIncreaseMm']<=.1
    with np.load(f,allow_pickle=False) as z:prior=z['nodes']
    latest=r/'settled.npz'
    with np.load(latest,allow_pickle=False) as z:nodes[i]=z['nodes']
    np.testing.assert_allclose(np.linalg.norm(nodes[i][:n]-prior[:n],axis=1).max(),
                               settled['settledVsCertifiedMaxMm'],atol=1e-12,rtol=0)
    hashes[label]=sha(latest)
for i,v in nodes.items():
    assert v.shape==rest.shape and np.isfinite(v).all()
    assert np.linalg.norm(v[fixed]-pins(g['poses'][i]['elev']),axis=1).max()<1e-9
target=root/'moving-targets.json'
assert sha(target)==sha(artifact/'moving-targets.json')
intervals=list(zip(range(4),range(1,5)))
center=b['center'];poses=g['poses']
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text());assert scale==cal['scale']
bone_key=os.environ['QA_BONE']
bones={'b':('FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
       'scapula':('FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')}
filename,expected=bones[bone_key]
path=Path('/tmp/upper-limb-atlas')/filename
assert sha(path)==expected
motion_bone='clavicle' if bone_key=='b' else 'scapula'
bound_path=Path(os.environ['QA_RIG_BOUND'])/f'rig-bound-{motion_bone}.json'
bounds=json.loads(bound_path.read_text())
assert bounds['bone']==motion_bone and bounds['gridSha256']==sha(target)
assert bounds['intervals']==4 and bounds['atlasVertices']>0
assert bounds['quaternionAndFieldFloatingPointExact'] is False
reserves={}
for r in bounds['rows']:
    key=(r['fromIndex'],r['toIndex'])
    assert key not in reserves and 0<r['pointBoundMm']<0.01
    reserves[key]=np.ceil(r['pointBoundMm']*1000)/1000
assert sorted(reserves)==intervals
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
bone_synthetic()
out=root/'audit';out.mkdir(parents=True,exist_ok=True)
rows=[]
for i,j in intervals:
    x,y=[nodes[k].astype(np.float32).astype(float) for k in (i,j)]
    ba,bb=poses[i][bone_key],poses[j][bone_key]
    assert ba['rest']==bb['rest'] and poses[i]['a']==poses[j]['a']==poses[0]['a']
    to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
    reserve=float(reserves[i,j])
    result=screen_triangle_depth(rest[:n][faces],(x[:n]*scale+center)[faces],(y[:n]*scale+center)[faces],
        ba['q'],bb['q'],ba['p'],bb['p'],scale,to_mm,signed_query,tolerance=.1-reserve,max_cells=2000000,relative_bound=True)
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    ok=bool(result['allTriangleDepthIntervalsWithinGuard'] and J['allElementsWithinGuard'] and
       distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature'])
    row=dict(fromDeg=poses[i]['elev'],toDeg=poses[j]['elev'],bone=bone_key,passed=ok,
             combinedUpperMm=result['maxCertifiedUpperIncreaseMm']+reserve if result['allTriangleDepthIntervalsWithinGuard'] else None,
             boneUnresolved=result['unresolvedTriangles'],boneViolations=result['violationTriangles'],volumeUnresolved=J['unresolvedCount'],
             distinctUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(q['unresolvedCount'] for q in shared['groups']))
    rows.append(dict(summary=row,boneDepth=result))
    print('V077_SETTLED_MOVING_CONTACT '+json.dumps(row,allow_nan=False),flush=True)
(out/'report.json').write_text(json.dumps(dict(rows=rows,waypointSha256=hashes,
   actualRigUpperBoundApplied=True,waypointEquilibriumChecked=True,fullIndependentReturnChecked=False,productAccepted=False),indent=2)+'\n')
if not all(r['summary']['passed'] for r in rows):raise SystemExit(2)
