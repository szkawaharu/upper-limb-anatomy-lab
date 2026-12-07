"""Test equilibrium at a moving trapezius waypoint while retaining the incoming constraints."""
import hashlib,json,os
from pathlib import Path
import numpy as np
from actual_bone_contact import ActualBoneContact,atlas_bones
from local_band_continuation import solve_band
from volumetric_reference import Solid
from material_pose import boundary_targets
from linear_volume_band import certify, synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from surface_crossing_screen import screen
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
scale=g['scale'];center=b['center']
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
    with np.load(f,allow_pickle=False) as z:nodes[i]=z['nodes']
    hashes[label]=sha(f)
for i,v in nodes.items():
    assert v.shape==rest.shape and np.isfinite(v).all()
    assert np.linalg.norm(v[fixed]-pins(g['poses'][i]['elev']),axis=1).max()<1e-9
label=os.environ['QA_STAGE'];assert label in ('into9','out9')
i,back,forward=(1,0,2) if label=='into9' else (3,2,4)
pose=g['poses'][i]
cage_surface=np.load(root/'pilot/reference/conforming.npz',allow_pickle=False)
assert np.array_equal(cage_surface['points'],rest[:n])
s=cage_surface
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be',
    'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
initial=nodes[i]
z,info=solve_band(solid,initial,contact=contact,target=pose,stretch_strength=1000,
    iterations=350,equilibrium_tolerance_mm=.0002,path_reference=nodes[back],path_destination=nodes[forward],path_cells=(34375,))
assert info['pathConstraintSides']==2
out=root/'settle';out.mkdir(parents=True,exist_ok=True)
report=dict(case=label,angle=pose['elev'],settled=bool(info['converged']),reason=info['reason'],
   waypointSha256=hashes[label],solverExplicitPathSides=2,continuousFaceBoneDepthChecked=False,productAccepted=False)
if info['converged']:
    r=lambda u:u.astype(np.float32).astype(float)
    U,V,W=map(r,(nodes[back],z,nodes[forward]))
    bnd=boundary_targets(rest,fixed,b['classes'],pose,center,scale)
    assert np.linalg.norm(z[fixed]-bnd,axis=1).max()<1e-9
    j=lambda x,y:certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    a0,a1=j(U,V),j(V,W)
    rows=[]
    for A,B,p in ((U,V,a0),(V,W,a1)):
        q=screen_linear_motion(A[:n],B[:n],faces);k=audit_shared_motion(A[:n],B[:n],faces)
        rows.append(dict(volumeUnresolved=p['unresolvedIds'],nonAdjacentUnresolved=q['unresolvedCount'],
          sharedUnresolved=sum(t['unresolvedCount'] for t in k['groups']),
          passed=p['allElementsWithinGuard'] and q['allNonadjacentPairsSeparatedByScreen'] and k['allSharedPairsSeparatedBeyondSharedFeature']))
    cr,_=screen(z[:n],faces);dep=contact.scan(V,pose)[0]
    report.update(settledVsCertifiedMaxMm=float(np.linalg.norm(z[:n]-initial[:n],axis=1).max()),
        mostRecentResidualMm=info['stages'][-1]['residualMm'],swept=rows,staticCrossingCount=len(cr),
        maxVertexDepthIncreaseMm=max(d['maxDepthIncreaseMm'] for d in dep))
    np.savez_compressed(out/'settled.npz',nodes=z)
(out/'report.json').write_text(json.dumps(dict(summary=report,solver=info),indent=2)+'\n')
print('V077_MOVING_WAYPOINT_SETTLE '+json.dumps(report,allow_nan=False),flush=True)
