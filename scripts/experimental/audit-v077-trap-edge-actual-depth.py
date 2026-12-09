# Independent continuous depth screen of stored right trapezius intervals.
# Motion is linear surface interpolation plus bone endpoint SLERP, not full rig motion.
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
import trap15_audit_inputs as trap15
import trap1525_audit_inputs as trap1525
import trap1550_audit_inputs as trap1550
import trap1575_audit_inputs as trap1575
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
seed_dir=Path(os.environ['QA_SEED']); ext=Path(os.environ['QA_EXTENSION'])
out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
p,f=[json.loads((d/'report.json').read_text()) for d in (seed_dir,ext)]
const_start=os.environ.get('QA_PILOT_FIRST_INTERVAL')=='1'
pilot_prefix=os.environ.get('QA_PILOT_SIX_INTERVALS')=='1'
pilot_final=os.environ.get('QA_PILOT_FINAL_INTERVAL')=='1'
return_prefix=os.environ.get('QA_RETURN12_PREFIX')=='1'
return_lower=os.environ.get('QA_RETURN12_LOWER')=='1'
beyond_second=os.environ.get('QA_BEYOND12_SECOND_INTERVAL')=='1'
beyond_first=os.environ.get('QA_BEYOND12_INTERVAL')=='1'
assert not (beyond_first and beyond_second)
beyond=beyond_first or beyond_second
advance13=os.environ.get('QA_ADVANCE13_FULL')=='1'
reverse13=os.environ.get('QA_REVERSE13_FULL')=='1'
advance15=os.environ.get('QA_ADVANCE15_FULL')=='1'
assert not (os.environ.get('QA_TRAP1475_ONLY')=='1' and not advance15)
stage1475=advance15 and os.environ.get('QA_TRAP1475_ONLY')=='1'
final15=advance15 and os.environ.get('QA_TRAP15_FINAL_ONLY')=='1'
assert not (stage1475 and final15)
return15_more=os.environ.get('QA_RETURN15_TO14')=='1'
return15_1425=os.environ.get('QA_RETURN15_TO1425')=='1'
return15_1400=os.environ.get('QA_RETURN15_TO1400')=='1'
return15_1375=os.environ.get('QA_RETURN15_TO1375')=='1'
return15_1350=os.environ.get('QA_RETURN15_TO1350')=='1'
return15_1325=os.environ.get('QA_RETURN15_TO1325')=='1'
return15_1300=os.environ.get('QA_RETURN15_TO1300')=='1'
retarget13=os.environ.get('QA_RETURN15_RETARGET13')=='1'
assert not retarget13 or return15_1300
assert not (return15_1425 or return15_1400 or return15_1375 or return15_1350 or return15_1325 or return15_1300) or return15_more
return15=return15_more or os.environ.get('QA_RETURN15_FIRST')=='1'
advance1575=os.environ.get('QA_ADVANCE1575_FULL')=='1'
assert not (advance1575 and os.environ.get('QA_ADVANCE1550_FULL')=='1')
advance1550=advance1575 or os.environ.get('QA_ADVANCE1550_FULL')=='1'
assert not (advance1550 and os.environ.get('QA_ADVANCE1525_FULL')=='1')
advance1525=advance1550 or os.environ.get('QA_ADVANCE1525_FULL')=='1'
forward_step=trap1575 if advance1575 else trap1550 if advance1550 else trap1525
start_pose_index=2 if advance1575 else 0
sparse13=advance13 or reverse13
assert sum([const_start,pilot_prefix,pilot_final,return_prefix,return_lower,beyond,advance13,reverse13,advance15,return15,advance1525])<=1
return_mode=return_prefix or return_lower
pilot_tail=pilot_prefix or pilot_final
pilot=const_start or pilot_tail
assert p['completed'] and p['lastAcceptedDeg']==(15.25 if advance1550 else 15 if (return15 or advance1525) else 13 if (advance15 or reverse13) else 12.25 if advance13 else 12 if (return_mode or beyond) else 10 if pilot else 9)
if advance1575:
    stored_entries,adaptive_pairs=trap1575.entries(seed_dir,Path(os.environ['QA_1550_PRIOR']),ext,os.environ['QA_TRAP1575_SHAPES'].split(','))
elif advance1525:
    stored_entries,adaptive_pairs=forward_step.entries(seed_dir,ext,os.environ['QA_TRAP1550_SHAPES' if advance1550 else 'QA_TRAP1525_SHAPES'].split(','))
elif return15:
    stored_entries,adaptive_pairs=(trap15.return15_to14 if return15_more else trap15.return15_first)(seed_dir,ext)
    if retarget13:
        stored_entries=trap15.return15_retarget13(stored_entries,adaptive_pairs,ext,Path(os.environ['QA_RETARGET13_ANCHOR']))
elif advance15:
    stored_entries,adaptive_pairs=trap15.entries(seed_dir,ext)
elif reverse13:
    assert f['completed'] and not f['rejected'] and not f['productAccepted']
    assert f['direction']=='independent-return' and f['sourceRunId']==47979225194
    assert f['lastAcceptedIndex']==6 and f['lastAcceptedDeg']==12
    assert f['frameGridSha256']=='33c147618e2a497ffdb3e6a0b0a8482461368969ec16c18d7e5ae1a44c00c33d'
    assert [(r['fromIndex'],r['index']) for r in f['rows']]==[(0,2),(2,4),(4,6)]
    assert [r['sha256'] for r in f['rows']]==[
        '1d7608bc493073ce19a5d0613982e258fae1875268b37787fdffe6378286d8cb',
        'b0e2abb2e1c7438d21fe1d4b1d1199ecdfdd386b3e7e8c33fd58edd142c815e6',
        '6835037ab89a30591a78dd20c8cb116ecc924f392282d5232dcf090c7c2f84a6']
elif advance13:
    assert f['completed'] and not f['rejected'] and not f['productAccepted']
    assert f['direction']=='forward' and f['sourceRunId']==47954272841
    assert f['lastAcceptedIndex']==4 and f['lastAcceptedDeg']==13
    assert f['frameGridSha256']=='ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
    assert [(r['fromIndex'],r['index']) for r in f['rows']]==[(0,2),(2,4)]
    assert [r['sha256'] for r in f['rows']]==[
        '714d057048ef4e32a66b9c954577900a29fbbb65c2df547ffb9916f13429317f',
        '47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22']
elif beyond:
    assert f['completed'] and not f['rejected'] and not f['productAccepted']
    assert f['direction']=='forward' and f['sourceRunId']==47780876267
    assert f['lastAcceptedIndex']==(2 if beyond_second else 1) and f['lastAcceptedDeg']==(12.25 if beyond_second else 12.125)
    assert f['frameGridSha256']==('f715360bf2cbb20503cf93f81e79f2f19ea897da91f468d78e00ebfde0a6871b' if beyond_second else '7d14d907c006e6375a1e82320558e2971ea656c6c0cab173d707dc13540710e4')
    if beyond_second:
        assert f['resumedFrom']['runId']==47934815998 and f['resumedFrom']['fullAuditRunId']==47944872645
    assert [r['sha256'] for r in f['rows']]==['323b81c90b338d043928d2647ceeb7ccc757fb636cd3f4898b2966fe27ce4feb']+(
        ['5d665488de75dcc24bf9df4a000edd89ebb90da8d52eaeef43c6552f7bc4b365'] if beyond_second else [])
elif return_mode:
    assert f['completed'] and f['direction']=='independent-return' and not f['rejected']
    assert f['sourceRunId']==47780876267 and f['lastAcceptedIndex']==(8 if return_lower else 4) and f['lastAcceptedDeg']==(10 if return_lower else 11)
    assert [r['sha256'] for r in f['rows']]==[
        '671be6204bd7544d1b12ea625e82180c47d9331ac8fa4da03411f1f66137acc8',
        '3cb4f7b3fb10180b9ee9640b751a319c30e040a062acbed4271e1b1affb74031',
        'f0f67ce60caa4ee5568b78d8c21b55843c0f5ebffbb13c214e9141d917c4b024',
        '0730dc55aa2da521f31bf36a883f712dc94e1de51a0fef8aa7235e4ed9cf4358',
    ] + ([
        'b76d6758b48155687edbf7d1d56be598d82762a3b852900415170e030f2d31f2',
        'd8b8a1dbb8d7b67627edbe3df9f4d7d571a3aa5a41be6630a9194f5c6030b4b9',
        'f932fc4a01cd8255e9596beed2229411af32cae298f1f9e00bd5154d80c2fa12',
        'eb0c9e8fac9bdddf3adb32ef4b7df837cc7abfd6eb88f8c03ed7b9d48dea02b2',
    ] if return_lower else [])
elif pilot_tail:
    assert not f['rejected']
    assert f['completed']==pilot_final
    assert f['resumedFrom']['runId']==(47764257134 if pilot_final else 47760670391)
    if pilot_final: assert f['lastAcceptedIndex']==8 and f['lastAcceptedDeg']==12
    assert [r['sha256'] for r in f['rows']]==[
        'afd2f0999a49ef5edcaec94e88f070edf2f214fa9c6d4fe1b10e3be7a2204316',
        '81a888e8d25134eb5c128eaf473ca54b3ed3cbd1b2ed2c27dde944355c423702',
        'e3907dbe81b33665148789dab2789caea6e7fe38f4979eb7e5bd50eaf6c3e969',
        'b1696fa1fe433971d8a317664db659a1351fb71746be476a7c56cf805871d2a2',
        '5ebf1bae9c8abf2ca7dc248b72d2666d09215824bb3db33865a703894a113211',
        '60bce34480c3756ac0c7e938649da07c4cae67c948001481b73e4d0041b4ec8b',
        '6e137692efe079428bcf2c234751186b895fcd15eef4c8a82405b4f097bd21b3',
    ] + (['8b9d9b97cd655f02ecdd686be18c47dd341f3c952927b5f23f59616294be168a'] if pilot_final else [])
else:
    assert (not f['completed'] and f['lastAcceptedDeg']==10.25) if const_start else (f['completed'] and f['lastAcceptedDeg']==10)
assert f['sourceReportSha256']==sha(seed_dir/'report.json')
target=ext/'targets.json';assert sha(target)==f['frameGridSha256']
grid=json.loads(target.read_text());poses=grid['poses'];scale=grid['worldUnitsPerMm']
assert [t['elev'] for t in poses]==([13,12.75,12.5,12.375,12.25,12.125,12] if reverse13 else [12.25,12.375,12.5,12.75,13] if advance13 else [12,12.125,12.25] if beyond_second else [12,12.125] if beyond_first else [12,11.75,11.5,11.25,11,10.75,10.5,10.25,10] if return_lower else [12,11.75,11.5,11.25,11] if return_prefix else [10,10.25,10.5,10.75,11,11.25,11.5,11.75,12] if pilot else trap15.RETURN15_ANGLES if return15 else forward_step.ANGLES if advance1525 else trap15.ANGLES if advance15 else [9,9.1875,9.375,9.5625,9.75,9.875,10])
if reverse13:
    seed_grid=seed_dir/'targets.json'
    assert sha(seed_grid)==p['frameGridSha256']=='ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
    assert {**poses[0],'index':4}==json.loads(seed_grid.read_text())['poses'][-1]
if advance13:
    seed_grid=seed_dir/'targets.json'
    assert sha(seed_grid)==p['frameGridSha256']=='f715360bf2cbb20503cf93f81e79f2f19ea897da91f468d78e00ebfde0a6871b'
    assert {**poses[0],'index':2}==json.loads(seed_grid.read_text())['poses'][-1]
if beyond:
    seed_grid=seed_dir/'targets.json'
    assert sha(seed_grid)==p['frameGridSha256']=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
    assert {**poses[0],'index':8}==json.loads(seed_grid.read_text())['poses'][-1]
nodes={};solid=None;hashes={}
initial=p['rows'][-1]
seed10='d6c5d41e2a62b38d0a4e6397a034380c6894295a49d2f439b900701ca5e132c6'
assert f['seedSha256']==initial['sha256']==(trap1550.SEED_SHA if advance1550 else trap15.RETURN15_SEED if (return15 or advance1525) else '47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22' if (reverse13 or advance15) else '5d665488de75dcc24bf9df4a000edd89ebb90da8d52eaeef43c6552f7bc4b365' if advance13 else '8b9d9b97cd655f02ecdd686be18c47dd341f3c952927b5f23f59616294be168a' if (return_mode or beyond) else seed10 if pilot else 'b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3')
if not (pilot_tail or return_mode or beyond or sparse13 or advance15 or return15 or advance1525): assert f['rows'][-1]['sha256']==('afd2f0999a49ef5edcaec94e88f070edf2f214fa9c6d4fe1b10e3be7a2204316' if const_start else seed10)
for i,(folder,e) in enumerate(stored_entries if (advance15 or return15 or advance1525) else [(seed_dir,initial)]+[(ext,r) for r in f['rows']]):
    pose_i=(e.get('poseIndex',e['index']) if i else start_pose_index) if (advance15 or return15 or advance1525) else i*2 if sparse13 else i
    if i and sparse13: assert e['fromIndex']==pose_i-2 and e['index']==pose_i and e['elev']==poses[pose_i]['elev']
    path=folder/e['file'];assert path.parent==folder and sha(path)==e['sha256'] and e['passed']
    if i and (pilot_tail or return_mode or beyond): assert e['fromIndex']==i-1 and e['elev']==poses[i]['elev']
    with np.load(path,allow_pickle=False) as a:
        assert int(a['index'])==e['index'] and e.get('poseIndex',e['index'])==((2 if advance1550 else 8 if (return15 or advance1525) else 4 if (reverse13 or advance15) else 2 if advance13 else 8 if (return_mode or beyond) else 6 if pilot else 96) if i==0 else pose_i)
        if solid is None:
            solid=Solid(a['rest'],a['tets'],a['fixed']);faces=a['faces'].copy();center=a['center'].copy();classes=a['classes'].copy()
        for k,v in [('rest',solid.rest),('tets',solid.tets),('fixed',solid.fixed),('faces',faces),('center',center),('classes',classes)]:assert np.array_equal(a[k],v),k
        z=a['nodes'].copy()
        assert np.linalg.norm(z[solid.fixed]-boundary_targets(solid.rest,solid.fixed,classes,poses[pose_i],center,scale),axis=1).max()<1e-9
        nodes[pose_i]=z.astype(np.float32).astype(float);hashes[str(pose_i)]=e['sha256']
assert sorted(nodes)==([start_pose_index]+[j for _,j in adaptive_pairs] if (advance15 or return15 or advance1525) else [0,2,4,6] if reverse13 else [0,2,4] if advance13 else list(range(3 if beyond_second else 2 if beyond_first else 9 if return_lower else 5 if return_prefix else 9 if pilot_final else 8 if pilot_prefix else 2 if const_start else 7)))
intervals=adaptive_pairs if (advance15 or return15 or advance1525) else [(0,2),(2,4),(4,6)] if reverse13 else [(0,2),(2,4)] if advance13 else list(zip(range(len(poses)-1),range(1,len(poses))))
group=int(os.environ['QA_GROUP']);assert group in range(2 if return_mode else 1 if (const_start or pilot_final or beyond or sparse13 or advance15 or return15 or advance1525) else 3)
selected=intervals[7:] if return15_1300 else intervals[6:] if return15_1325 else intervals[5:] if return15_1350 else intervals[4:] if return15_1375 else intervals[3:] if return15_1400 else intervals[2:] if return15_1425 else intervals[1:] if return15_more else intervals[-1:] if (stage1475 or final15) else intervals if (sparse13 or advance15 or return15 or advance1525) else intervals[-1:] if beyond_second else intervals if beyond_first else intervals[4+2*group:6+2*group] if return_lower else intervals[-1:] if pilot_final else intervals[1+2*group:3+2*group] if pilot_prefix else intervals[:1] if const_start else intervals[2*group:2*group+2]
retry=True
budget=2000000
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
assert bounds['bone']==motion_bone and bounds['atlasVertices']>0
if return_mode:
    forward_grid=seed_dir/'targets.json'
    assert sha(forward_grid)==bounds['gridSha256']==p['frameGridSha256']=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
    forward_poses=json.loads(forward_grid.read_text())['poses']
    assert poses==[dict(v,index=i) for i,v in enumerate(reversed(forward_poses[-len(poses):]))]
    assert bounds['intervals']==8
    assert sorted((r['fromIndex'],r['toIndex']) for r in bounds['rows'])==list(zip(range(8),range(1,9)))
elif return15:
    assert bounds['gridSha256']==sha(target)==trap15.RETURN15_GRID and bounds['intervals']==12
    assert bounds['reversedFromGridSha256']==trap15.GRID_SHA and bounds['sourceRunId']==48067809553
    assert [(r['fromIndex'],r['toIndex']) for r in bounds['rows']]==trap15.ALLOWED
    assert all(0<=r['sampleMaxMm']<=r['pointBoundMm']<.05 for r in bounds['rows'])
    for i,pose in enumerate(poses):
        assert bounds['poses'][str(i)]==pose[bone_key]
elif advance1525:
    assert bounds['gridSha256']==sha(target)==(trap1550.GRID if advance1550 else trap1525.NEW_GRID_SHA) and bounds['intervals']==len(forward_step.ALLOWED)
    assert [(r['fromIndex'],r['toIndex']) for r in bounds['rows']]==forward_step.ALLOWED
    assert all(0<=r['sampleMaxMm']<=r['pointBoundMm']<.05 for r in bounds['rows'])
    assert bounds['poses']=={str(i):pose[bone_key] for i,pose in enumerate(poses)}
elif advance15:
    assert bounds['gridSha256']==sha(target)==trap15.GRID_SHA and bounds['intervals']==12
    assert [(r['fromIndex'],r['toIndex']) for r in bounds['rows']]==trap15.ALLOWED
    assert all(0<=r['sampleMaxMm']<=r['pointBoundMm']<.05 for r in bounds['rows'])
elif reverse13:
    assert bounds['gridSha256']==sha(target) and bounds['intervals']==9
    assert sorted((r['fromIndex'],r['toIndex']) for r in bounds['rows'])==[
        (0,1),(0,2),(1,2),(2,3),(2,4),(3,4),(4,5),(4,6),(5,6)]
else:
    assert bounds['gridSha256']==sha(target) and bounds['intervals']==len(intervals)
assert bounds['quaternionAndFieldFloatingPointExact'] is False
reserves={}
for r in bounds['rows']:
    key=(r['fromIndex'],r['toIndex'])
    if return_mode:
        # Reversal just traverses the same true curve and SLERP chord in reverse.
        if not return_lower and key[0]<4: continue
        key=(8-key[1],8-key[0])
    if (reverse13 or advance15 or return15 or advance1525) and key not in selected: continue
    bound=r['pointBoundMm']
    assert key not in reserves and np.isfinite(bound) and bound>0
    # The partial audit certifies only the selected interval, not the later grid.
    if not (pilot_tail or return_mode or sparse13 or advance15 or return15 or advance1525) and (not const_start or key in selected):
        assert bound<.01, (key,bound)
    reserves[key]=np.ceil(r['pointBoundMm']*1000)/1000
assert sorted(reserves)==(selected if (stage1475 or final15 or return15_more) else intervals)
assert all(0<reserves[key]<.1 for key in selected)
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
n=int(faces.max()+1);rest=solid.rest[:n];rows=[]
report=dict(group=group,expectedIntervals=selected,relativeTaylorBound=retry,maxCells=budget,sourceRuns=([trap1575.PREVIOUS_RUN,trap1575.SOLVE_RUN] if advance1575 else [trap1550.SEED_RUN,trap1550.SOLVE_RUN] if advance1550 else [trap15.FINAL15_RUN,trap1525.SOLVE_RUN] if advance1525 else [trap15.FINAL15_RUN,trap15.RETURN15_RUN,(trap15.RETURN15_TO1300_RUN if return15_1300 else trap15.RETURN15_TO1325_RUN if return15_1325 else trap15.RETURN15_TO1350_RUN if return15_1350 else trap15.RETURN15_TO1375_RUN if return15_1375 else trap15.RETURN15_TO1400_RUN if return15_1400 else trap15.RETURN15_TO1425_RUN if return15_1425 else trap15.RETURN15_TO145_RUN if os.environ.get('QA_RETURN15_TO145')=='1' else trap15.RETURN15_TO14_RUN)] if return15_more else [trap15.FINAL15_RUN,trap15.RETURN15_RUN] if return15 else [*trap15.SOURCE_RUNS,trap15.STAGE1475_RUN,trap15.FINAL15_RUN] if final15 else [*trap15.SOURCE_RUNS,trap15.STAGE1475_RUN] if stage1475 else trap15.SOURCE_RUNS if advance15 else [47979225194,48045281383] if reverse13 else [47954272841,47979225194] if advance13 else [47780876267,47954272841] if beyond_second else [47780876267,47934815998] if beyond_first else [47780876267,47811008886] if return_lower else [47780876267,47802513316] if return_prefix else [47635927220,47780876267] if pilot_final else [47635927220,47764257134] if pilot_prefix else [47635927220,47760670391] if const_start else [47505719050,47635927220]) + ([47979225194,48302233990] if retarget13 else []),snapshotSha256=hashes,bone=bone_key,boneSha256=sha(path),
    motion='stored float32 muscle vertices linear; bone endpoint SLERP',actualRigUpperBoundApplied=True,rigBoundSha256=sha(bound_path),allFiguresNumericalModelOnly=True,
    allBonesValidated=False,productAccepted=False,rows=rows)
for i,j in selected:
    x,y=nodes[i],nodes[j];ba,bb=poses[i][bone_key],poses[j][bone_key];assert ba['rest']==bb['rest']
    # a=trunk identity for this grid, source and material charts coincide.
    assert poses[i]['a']==poses[j]['a']==poses[0]['a']
    to_mm=lambda local:(local+np.asarray(ba['rest'])-center)/scale
    reserve=float(reserves[i,j])
    result=screen_triangle_depth(rest[faces],(x[:n]*scale+center)[faces],(y[:n]*scale+center)[faces],
        ba['q'],bb['q'],ba['p'],bb['p'],scale,to_mm,signed_query,tolerance=.1-reserve,max_cells=budget,relative_bound=retry)
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(fromIndex=i,toIndex=j,fromDeg=poses[i]['elev'],toDeg=poses[j]['elev'],boneDepth=result,rigReserveMm=reserve,combinedCertifiedUpperMm=(result['maxCertifiedUpperIncreaseMm']+reserve if result['allTriangleDepthIntervalsWithinGuard'] else None),volume=J,distinct=distinct,shared=shared,
        passed=bool(result['allTriangleDepthIntervalsWithinGuard'] and J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature']))
    rows.append(row);(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('V077_FORWARD_FULL_AUDIT '+json.dumps(dict(fromIndex=i,toIndex=j,passed=row['passed'],rigReserveMm=reserve,combinedCertifiedUpperMm=row['combinedCertifiedUpperMm'],boneDepth=result,
        volumeUnresolved=J['unresolvedCount'],distinctUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
assert len(rows)==len(selected)
report['allIntervalsPassed']=all(r['passed'] for r in rows)
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('V077_FORWARD_FULL_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','snapshotSha256')}),flush=True)
if not report['allIntervalsPassed']:raise SystemExit(2)
