"""Requalify the independent lower return, including actual normal bone trajectories."""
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
root=Path('test-results')
target=root/'lower-return-targets.json'
g=json.loads(target.read_text());poses=g['poses'];scale=g['scale']
angles=[p['elev'] for p in poses]
assert len(angles)==28 and angles==sorted(set(angles)) and angles[0]==0 and angles[-1]==9
intervals=list(zip(range(27),range(1,28)))
group=int(os.environ['QA_GROUP']);assert 0<=group<4
selected=intervals[7*group:7*group+7]
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as a:
    rest,faces,classes,center=a['nodes'],a['sourceFaces'],a['classes'],a['centerWorld']
    assert scale==float(a['worldUnitsPerMm'])
    fixed=np.flatnonzero(classes>=0)
    solid=Solid(rest,a['tets'],fixed,element_weights=a['weights'])
n=int(faces.max()+1);assert n==23187 and len(faces)==46402
nodes={};hashes={}
def read(p,deg,digest=None):
    s=sha(p)
    if digest is not None:assert s==digest
    with np.load(p,allow_pickle=False) as x:v=x['nodes']
    assert v.shape==rest.shape and np.isfinite(v).all() and deg not in nodes
    pose=poses[angles.index(deg)]
    pins=boundary_targets(rest,fixed,classes,pose,center,scale)
    assert np.linalg.norm(v[fixed]-pins,axis=1).max()<1e-9
    nodes[deg]=v.astype(np.float32).astype(float)
    hashes[str(deg)]=s
start=root/'static'/'static9.npz'
sm=json.loads(start.with_suffix('.json').read_text())
assert sm['converged'] and sm['start']=='return' and sm['maxStartDeltaMm']<.001
read(start,9)
chunks=[(root/'low' ,['8.8125','8.625'],None,'76d3454bc5323fe3931aec472e1cae1c25564ca4ff6c8c6783e30ce98f65b00b'),
        (root/'mid'/'continue-return',['8.25','8.15625','8.0625','7.875','7.5','7.125','6.75'],
         '76d3454bc5323fe3931aec472e1cae1c25564ca4ff6c8c6783e30ce98f65b00b','03d633efb3ed32c16d343d44df52476a9b2a67491e5b5f470c798c0dc3cddb8d'),
        (root/'neutral'/'continue-return',[str(i*.375) for i in range(17,-1,-1)],
         '03d633efb3ed32c16d343d44df52476a9b2a67491e5b5f470c798c0dc3cddb8d','df162e1c3b0a3f98801068ca9ae85102b651d81cbc383b564e890051307a7f5e')]
for folder,wanted,seedSha,lastSha in chunks:
    report=json.loads((folder/'report.json').read_text())
    if seedSha is None:assert report['startAnchorSha256']==sha(start)
    else:assert report['seedSha256']==seedSha
    rows=[q['summary'] for q in report['rows']]
    assert [q['toDeg'] for q in rows]==list(map(float,wanted)) and rows[-1]['sha256']==lastSha
    for row in rows:
        p=folder/row['file']
        assert p.parent==folder and row['passed']
        read(p,row['toDeg'],row['sha256'])
assert set(nodes)==set(angles) and np.linalg.norm(nodes[0][:n]-rest[:n],axis=1).max()<.001
assert g.get('descendingInputsReorderedForAudit') is True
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
assert bounds['intervals']==27 and bounds['atlasVertices']>0
assert bounds['quaternionAndFieldFloatingPointExact'] is False
reserves={}
for r in bounds['rows']:
    key=(r['fromIndex'],r['toIndex'])
    assert key not in reserves and 0<r['pointBoundMm']<0.1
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
synthetic()
out=root/'return-contact';out.mkdir(parents=True,exist_ok=True)
rows=[]
for i,j in selected:
    x,y=nodes[angles[i]],nodes[angles[j]]
    ba,bb=poses[i][bone_key],poses[j][bone_key]
    assert ba['rest']==bb['rest'] and poses[i]['a']==poses[j]['a']==poses[0]['a']
    reserve=float(reserves[i,j]);assert 0<reserve<.1
    to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
    d=screen_triangle_depth(rest[:n][faces],(x[:n]*scale+center)[faces],(y[:n]*scale+center)[faces],
        ba['q'],bb['q'],ba['p'],bb['p'],scale,to_mm,signed_query,tolerance=.1-reserve,max_cells=2000000,relative_bound=True)
    v=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    q=screen_linear_motion(x[:n],y[:n],faces)
    k=audit_shared_motion(x[:n],y[:n],faces)
    good=d['allTriangleDepthIntervalsWithinGuard'] and v['allElementsWithinGuard'] and q['allNonadjacentPairsSeparatedByScreen'] and k['allSharedPairsSeparatedBeyondSharedFeature']
    row=dict(fromDeg=angles[j],toDeg=angles[i],bone=bone_key,passed=bool(good),
      volumeUnresolved=v['unresolvedCount'],nonadjacentUnresolved=q['unresolvedCount'],
      sharedUnresolved=sum(a['unresolvedCount'] for a in k['groups']),
      boneUnresolved=d['unresolvedTriangles'],boneViolations=d['violationTriangles'],
      combinedUpperMm=d['maxCertifiedUpperIncreaseMm']+reserve if d['allTriangleDepthIntervalsWithinGuard'] else None)
    rows.append(dict(summary=row,boneDepth=d))
    print('V077_NEW_LOWER_CONTACT '+json.dumps(row,allow_nan=False),flush=True)
    (out/'report.json').write_text(json.dumps(dict(actualRigBoundApplied=True,productAccepted=False,
        contactAuditedOnDescendingSolvedShapes=True,sourceSha256=hashes,rows=rows),indent=2)+'\n')
if not all(r['summary']['passed'] for r in rows):raise SystemExit(2)
