"""Audit the new 10-to-9.75 degree return and the matching old-return join."""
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
ext=root/'forward'
target=ext/'targets.json'
assert sha(target)=='652c1e414cab20ba391a85854c7435dc98a1033d57272f0368b1ca360cdcf673'
grid=json.loads(target.read_text());poses=grid['poses'];scale=grid['worldUnitsPerMm']
assert [q['elev'] for q in poses]==[9,9.1875,9.375,9.5625,9.75,9.875,10]
intervals=list(zip(range(6),range(1,7)))
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as a:
    rest,faces,classes,center=a['nodes'],a['sourceFaces'],a['classes'],a['centerWorld']
    assert scale==float(a['worldUnitsPerMm'])
    fixed=np.flatnonzero(classes>=0)
    solid=Solid(rest,a['tets'],fixed,element_weights=a['weights'])
n=int(faces.max()+1);assert n==23187 and len(faces)==46402
nodes={};hashes={}
def read(p,degree,expected,index):
    assert sha(p)==expected
    with np.load(p,allow_pickle=False) as a:
        assert int(a['index'])==index
        for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
            assert np.array_equal(a[k],v),k
        v=a['nodes']
    f=next(o for o in poses if o['elev']==degree)
    assert np.linalg.norm(v[fixed]-boundary_targets(rest,fixed,classes,f,center,scale),axis=1).max()<1e-9
    nodes[degree]=v
    hashes[str(degree)]=expected
up=root/'new-upper-return'
trial=root/'new-below-10'
old=root/'old-tight-return'
reports=[json.loads((d/'report.json').read_text()) for d in (up,trial,old)]
u,t,r=reports
assert all(o['completed'] and o['direction']=='independent-return' for o in reports)
assert u['lastAcceptedDeg']==10 and t['lastAcceptedDeg']==9.75 and r['lastAcceptedDeg']==9
assert t['sourceRunId']==47811008886 and t['sourceReportSha256']==sha(up/'report.json')
assert r['sourceRunId']==47635927220
assert sha(trial/'targets.json')==t['frameGridSha256']=='51b9a62a8ff6527decd57be0657999822e9e8a133abeb89bc666be31a02156f8'
assert sha(old/'targets.json')==r['frameGridSha256']=='f4641acd2a05cff32999532c9b9babfe4bf4b29f3e6d72cd62a9074075d08681'
tg=json.loads((trial/'targets.json').read_text())
assert tg=={**grid,'poses':[dict(p,index=i) for i,p in enumerate(reversed(poses[-3:]))]}
def row_at(report,ang):
    row,=[q for q in report['rows'] if q['elev']==ang]
    assert row['passed']
    return row
assert [q['elev'] for q in t['rows']]==[9.875,9.75]
left=[(up,u,10,'eb0c9e8fac9bdddf3adb32ef4b7df837cc7abfd6eb88f8c03ed7b9d48dea02b2',8),
      (trial,t,9.875,'715e84f7783657e382357a82bc43c0ba7d6c1b5fe828cd9a17b230a2ec3bb443',1),
      (trial,t,9.75,'3823441b49a8d08096fb9d6ffc2e11680129575efe4bed7c28e7519f56870c0d',2)]
assert t['seedSha256']==left[0][3]
anchor='07bd41537fe721f64bc749418c8129d3b948e1620120c0c7cbb82a63382c43cd'
old_grid=json.loads((old/'targets.json').read_text())
assert old_grid['poses']==list(reversed(poses))
assert old_grid['poses'][2]['elev']==9.75 and old_grid['poses'][2]['index']==4
# Snapshot indices are traversal ordinals, unlike the original rig IDs.
left.append((old,r,9.75,anchor,2))
for i,(folder,rep,ang,digest,index) in enumerate(left):
    row=row_at(rep,ang)
    path=folder/row['file']
    assert path.parent==folder and row['sha256']==digest and row['index']==index, (folder.name,ang,row['index'],index,row['sha256'])
    if i==3: new=nodes[ang]
    read(path,ang,digest,index)
stable=nodes[9.75]
nodes[9.75]=new
hashes['9.75']=left[2][3]
u32,s32=(a.astype(np.float32).astype(float) for a in (new,stable))
gap=float(np.linalg.norm(s32[:n]-u32[:n],axis=1).max())
assert gap<=.001 and np.linalg.norm(stable[fixed]-new[fixed],axis=1).max()<1e-9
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
assert bounds['intervals']==6 and bounds['atlasVertices']>0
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
synthetic()
rows=[];out=root/'upper-contact';out.mkdir(parents=True,exist_ok=True)
for i,j in [(6,5),(5,4),(4,4)]:
    d0,d1=poses[i]['elev'],poses[j]['elev']
    a,b=nodes[d0],stable if i==j else nodes[d1]
    x,y=[q.astype(np.float32).astype(float) for q in (a,b)]
    ba,bb=poses[i][bone_key],poses[j][bone_key]
    assert ba['rest']==bb['rest'] and poses[i]['a']==poses[j]['a']==poses[0]['a']
    reserve=0. if i==j else float(reserves[j,i])
    to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
    z=screen_triangle_depth(rest[:n][faces],(x[:n]*scale+center)[faces],(y[:n]*scale+center)[faces],
       ba['q'],bb['q'],ba['p'],bb['p'],scale,to_mm,signed_query,tolerance=.1-reserve,max_cells=2000000,relative_bound=True)
    v=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    q=screen_linear_motion(x[:n],y[:n],faces);k=audit_shared_motion(x[:n],y[:n],faces)
    ok=z['allTriangleDepthIntervalsWithinGuard'] and v['allElementsWithinGuard'] and q['allNonadjacentPairsSeparatedByScreen'] and k['allSharedPairsSeparatedBeyondSharedFeature']
    row=dict(fromDeg=d0,toDeg=d1,bone=bone_key,fixedPoseJoin=i==j,passed=bool(ok),
       combinedUpperMm=z['maxCertifiedUpperIncreaseMm']+reserve if z['allTriangleDepthIntervalsWithinGuard'] else None,
       volumeUnresolved=v['unresolvedCount'],distinctUnresolved=q['unresolvedCount'],
       sharedUnresolved=sum(a['unresolvedCount'] for a in k['groups']),
       boneUnresolved=z['unresolvedTriangles'],boneViolations=z['violationTriangles'])
    rows.append(dict(summary=row,boneDepth=z))
    print('V077_BELOW10_RETURN_CONTACT '+json.dumps(row,allow_nan=False),flush=True)
    (out/'report.json').write_text(json.dumps(dict(rows=rows,seedAndReturnSha256=hashes,
         lowerAnchorSha256=anchor,anchorGapMm=gap,
         fixedPoseJoinIsNotAnIndependentSolve=True,productAccepted=False),indent=2)+'\n')
if not all(r['summary']['passed'] for r in rows):raise SystemExit(2)
