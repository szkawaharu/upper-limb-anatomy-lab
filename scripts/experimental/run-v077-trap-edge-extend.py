"""Trial extension from a pinned accepted state; not a release candidate."""
import os,json,hashlib,time,shutil
from pathlib import Path
from itertools import combinations
import faulthandler
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from local_band_continuation import solve_band,metrics
from material_pose import boundary_targets
from actual_bone_contact import ActualBoneContact,atlas_bones
from surface_crossing_screen import screen
from linear_volume_band import certify,controls
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion

stretch_strength=float(os.environ.get('QA_STRETCH','100'))
assert np.isfinite(stretch_strength) and stretch_strength>0
residual_mm=float(os.environ.get('QA_EQUILIBRIUM_MM','.001'))
inner_iterations=int(os.environ.get('QA_INNER_ITERATIONS','150'))
assert np.isfinite(residual_mm) and 0<residual_mm<=.001 and 150<=inner_iterations<=500
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=Path(os.environ['QA_INPUT']);prior_dir=Path(os.environ['QA_RESUME']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
meta=json.loads(Path('tests/fixtures/v076-trap-upper-reference/metadata.json').read_text())
pilot=json.loads((src/'report.json').read_text())
assert pilot['allDiscreteMaterialGuardsPassed'] and pilot['fixtureSha256']==meta['sha256']
old=json.loads((prior_dir/'report.json').read_text())
assert old['completed'] and old['lastAcceptedIndex']==96 and old['lastAcceptedDeg']==9
assert old['fixtureSha256']==meta['sha256'] and old['stretchStrength']==1000
entry=old['rows'][-1]
assert entry['index']==96 and entry['passed']
active=set(entry['solver']['pathActiveCellIds'])
assert 34375 in active
return_dir=os.environ.get('QA_RETURN_FROM')
is_return=return_dir is not None
continue_dir=os.environ.get('QA_CONTINUE_FROM')
is_extension=continue_dir is not None
return12_dir=os.environ.get('QA_RETURN_FROM_12')
is_return12=return12_dir is not None
resume_return11=os.environ.get('QA_RESUME_RETURN_FROM_11')
assert not (resume_return11 and os.environ.get('QA_RESUME_RETURN_FROM_115'))
resume_return12=resume_return11 or os.environ.get('QA_RESUME_RETURN_FROM_115')
assert not resume_return12 or is_return12
below10_dir=os.environ.get('QA_RETURN_BELOW_10')
is_below10=below10_dir is not None
beyond12_dir=os.environ.get('QA_BEYOND_12_FROM')
is_beyond12=beyond12_dir is not None
up_to13_dir=os.environ.get('QA_ADVANCE_TO_13_FROM')
is_advance13=up_to13_dir is not None
up_to15_dir=os.environ.get('QA_ADVANCE_TO_15_FROM')
is_advance15=up_to15_dir is not None
return13_dir=os.environ.get('QA_RETURN_FROM_13')
is_return13=return13_dir is not None
return15_dir=os.environ.get('QA_RETURN_FROM_15')
is_return15=return15_dir is not None
advance1525_dir=os.environ.get('QA_ADVANCE_TO_1525_FROM')
is_advance1525=advance1525_dir is not None
advance1550_dir=os.environ.get('QA_ADVANCE_TO_1550_FROM')
is_advance1550=advance1550_dir is not None
resume12125=os.environ.get('QA_RESUME_FROM_12125')
assert not resume12125 or is_beyond12
assert sum([is_return,is_extension,is_return12,is_below10,is_beyond12,is_advance13,is_return13,is_advance15,is_return15,is_advance1525,is_advance1550])<=1
target_path=out/'targets.json'
expected=[9,9.1875,9.375,9.5625,9.75,9.875,10]
if is_return:
    forward=Path(return_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='652c1e414cab20ba391a85854c7435dc98a1033d57272f0368b1ca360cdcf673'
    grid=json.loads(forward_target.read_text())
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and forward_report['stretchStrength']==stretch_strength==1000
    assert forward_report['fixtureSha256']==meta['sha256'] and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['seedSha256']==entry['sha256']
    assert [r['index'] for r in forward_report['rows']]==list(range(1,7))
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    grid['poses']=list(reversed(grid['poses']))
    target_path.write_text(json.dumps(grid,indent=2)+'\n')
    expected.reverse()
elif is_below10:
    forward=Path(below10_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='3f7d9b1e95182cf9f86db90f63877c7bac8f8b8f8f39dd4f3aa0fb80c4674f14'
    high_grid=json.loads(forward_target.read_text())
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and forward_report['lastAcceptedIndex']==8 and forward_report['lastAcceptedDeg']==10
    assert forward_report['direction']=='independent-return' and not forward_report['rejected']
    assert forward_report['stretchStrength']==stretch_strength==1000 and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['fixtureSha256']==meta['sha256']
    incoming=Path(os.environ['QA_BELOW_10_GRID'])
    assert sha(incoming)=='652c1e414cab20ba391a85854c7435dc98a1033d57272f0368b1ca360cdcf673'
    grid=json.loads(incoming.read_text())
    assert {**high_grid['poses'][-1],'index':6}==grid['poses'][-1]
    assert high_grid['id']==grid['id']==meta['id'] and high_grid['worldUnitsPerMm']==grid['worldUnitsPerMm']
    expected=[10,9.875,9.75]
    grid['poses']=[dict(p,index=i) for i,p in enumerate(reversed(grid['poses'][-3:]))]
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    target_path.write_text(json.dumps(grid,indent=2)+'\n')
elif is_return12:
    forward=Path(return12_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
    grid=json.loads(forward_target.read_text())
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and forward_report['lastAcceptedIndex']==8 and forward_report['lastAcceptedDeg']==12
    assert forward_report['stretchStrength']==stretch_strength==1000 and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['fixtureSha256']==meta['sha256'] and not forward_report['rejected']
    assert [r['index'] for r in forward_report['rows']]==list(range(1,9))
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    expected=[12,11.75,11.5,11.25,11,10.75,10.5,10.25,10] if resume_return11 else [12,11.75,11.5,11.25,11] if resume_return12 else [12,11.75,11.5]
    grid['poses']=[dict(p,index=i) for i,p in enumerate(reversed(grid['poses'][-len(expected):]))]
    target_path.write_text(json.dumps(grid,indent=2)+'\n')
elif is_advance1550:
    assert inner_iterations==300 and stretch_strength==1000 and residual_mm==.001
    import trap1525_audit_inputs as checked
    forward=Path(advance1550_dir)
    forward_target=forward/'targets.json'
    forward_report=checked.load(forward,'report.json')
    frames,pairs=checked.entries(Path(os.environ['QA_1550_INITIAL15']),forward,['8211943013f9c2ce8aa2b5e7aff155f15559e46ded6cf5462576d0611f740f68'])
    assert pairs==[(0,2)] and forward_report['fixtureSha256']==meta['sha256']
    old_grid=json.loads(forward_target.read_text())
    hashes={str(i):r['sha256'] for i,(_,r) in zip((0,2),frames,strict=True)}
    last=frames[-1][1]
    audit_root=Path(os.environ['QA_1550_SOURCE_AUDIT'])
    audits={}
    for bone in ['b','scapula']:
        path=audit_root/bone/'report.json'
        aq=json.loads(path.read_text())
        assert aq['bone']==bone and aq['sourceRuns']==[checked.FINAL15_RUN,checked.SOLVE_RUN]
        assert aq['expectedIntervals']==[[0,2]] and aq['snapshotSha256']==hashes
        assert aq['actualRigUpperBoundApplied'] and aq['allIntervalsPassed'] and not aq['productAccepted']
        row,=aq['rows']
        assert (row['fromIndex'],row['toIndex'])==(0,2) and row['passed'] and row['combinedCertifiedUpperMm']<=.1
        assert row['boneDepth']['triangles']==46402 and row['boneDepth']['unresolvedTriangles']==row['boneDepth']['violationTriangles']==0
        audits[bone]=sha(path)
    path=audit_root/'tangent'/'trap-surface-bound-1525.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    row,=t['rows']
    assert (row['fromDeg'],row['toDeg'])==(15,15.25) and row['passed'] and row['faces']==46402
    assert row['violations']==row['unresolved']==0 and .5<=row['minStretchLower']<=row['maxStretchUpper']<=2.
    audits['tangent']=sha(path)
    active.update(last['solver']['pathActiveCellIds'])
    incoming=Path(os.environ['QA_ADVANCE_TO_1550_GRID'])
    assert sha(incoming)=='4133ee34982fb9c342d785675524b7fbb9e20c0300d3b165fa5e418746a79483'
    preflight=json.loads(incoming.with_name('preflight.json').read_text())
    assert preflight['gridHash']==sha(incoming) and preflight['seedHash']==last['sha256']
    assert preflight['verifiedAuditRun']==48362553434 and preflight['sameStartPose']
    assert not preflight['solved'] and not preflight['productAccepted']
    assert preflight['primaryIndices']==[0,2,4,6] and preflight['fallbackIndices']==[1,3,5]
    expected=[15.25+i/8 for i in range(7)]
    assert preflight['angles']==expected
    grid=json.loads(incoming.read_text())
    assert {k:v for k,v in grid.items() if k!='poses'}=={k:v for k,v in old_grid.items() if k!='poses'}
    assert {**grid['poses'][0],'index':2}==old_grid['poses'][-1]
    assert all(p['index']==i and p['plane']==0 and p['backend']=='validated-field' for i,p in enumerate(grid['poses']))
    for bone in ['clavicle','scapula']:
        bounds=json.loads(incoming.with_name(f'rig-bound-{bone}.json').read_text())
        assert bounds['gridSha256']==sha(incoming) and bounds['bone']==bone and bounds['intervals']==9
        assert [(r['fromIndex'],r['toIndex']) for r in bounds['rows']]==[(a,b) for i in range(0,6,2) for a,b in ((i,i+1),(i,i+2),(i+1,i+2))]
        assert all(0<=r['sampleMaxMm']<=r['pointBoundMm']<.05 for r in bounds['rows'])
        assert bounds['poses']=={str(i):p['b' if bone=='clavicle' else 'scapula'] for i,p in enumerate(grid['poses'])}
    target_path.write_bytes(incoming.read_bytes())
elif is_return15 or is_advance1525:
    assert inner_iterations==300 and stretch_strength==1000 and residual_mm==.001
    assert os.environ.get('QA_TRAP15_FINAL_ONLY')=='1'
    import trap15_audit_inputs as checked15
    forward=Path(advance1525_dir if is_advance1525 else return15_dir)
    forward_target=forward/'targets.json'
    forward_report=json.loads((forward/'report.json').read_text())
    frames,pairs=checked15.entries(Path(os.environ['QA_RETURN15_INITIAL13']),forward)
    assert pairs==[(0,2),(2,4),(4,6),(6,7),(7,8)]
    assert forward_report['fixtureSha256']==meta['sha256']
    last=frames[-1][1]
    assert last['sha256']=='5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040'
    expected_hashes={str(i):r['sha256'] for i,(_,r) in zip((0,2,4,6,7,8),frames,strict=True)}
    audit_root=Path(os.environ['QA_RETURN15_FORWARD_AUDIT'])
    audits={}
    for bone in ['b','scapula']:
        path=audit_root/bone/'report.json'
        aq=json.loads(path.read_text())
        assert aq['bone']==bone and aq['sourceRuns']==[*checked15.SOURCE_RUNS,checked15.STAGE1475_RUN,checked15.FINAL15_RUN]
        assert aq['expectedIntervals']==[[7,8]] and aq['snapshotSha256']==expected_hashes
        assert aq['actualRigUpperBoundApplied'] and aq['allIntervalsPassed'] and not aq['productAccepted']
        row,=aq['rows']
        assert (row['fromIndex'],row['toIndex'])==(7,8) and row['passed'] and row['combinedCertifiedUpperMm']<=.1
        assert row['boneDepth']['triangles']==46402 and row['boneDepth']['unresolvedTriangles']==row['boneDepth']['violationTriangles']==0
        audits[bone]=sha(path)
    path=audit_root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    row,=t['rows']
    assert (row['fromDeg'],row['toDeg'])==(14.75,15) and row['passed'] and row['faces']==46402
    assert row['violations']==row['unresolved']==0 and .5<=row['minStretchLower']<=row['maxStretchUpper']<=2.
    audits['tangent']=sha(path)
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    if is_advance1525:
        incoming=Path(os.environ['QA_ADVANCE_TO_1525_GRID'])
        assert sha(incoming)=='c5008834ba4547ee505d83840ab4718a889612bba4c2278472fe4578d627ad9c'
        preflight=json.loads(incoming.with_name('preflight.json').read_text())
        assert preflight['gridHash']==sha(incoming) and preflight['seedHash']==last['sha256']
        assert preflight['verifiedAuditRun']==48160514851 and preflight['sameStartPose']
        assert not preflight['solved'] and not preflight['productAccepted']
        assert preflight['primaryIndices']==[0,2] and preflight['fallbackIndices']==[1]
        grid=json.loads(incoming.read_text())
        old_grid=json.loads(forward_target.read_text())
        assert {k:v for k,v in grid.items() if k!='poses'}=={k:v for k,v in old_grid.items() if k!='poses'}
        assert {**grid['poses'][0],'index':8}==old_grid['poses'][-1]
        expected=[15,15.125,15.25]
        assert preflight['angles']==expected
        assert all(p['index']==i and p['plane']==0 and p['backend']=='validated-field' for i,p in enumerate(grid['poses']))
        for bone in ['clavicle','scapula']:
            bounds=json.loads(incoming.with_name(f'rig-bound-{bone}.json').read_text())
            assert bounds['gridSha256']==sha(incoming) and bounds['bone']==bone and bounds['intervals']==3
            assert [(r['fromIndex'],r['toIndex']) for r in bounds['rows']]==[(0,1),(0,2),(1,2)]
            assert all(0<=r['sampleMaxMm']<=r['pointBoundMm']<.05 for r in bounds['rows'])
            assert bounds['poses']=={str(i):p['b' if bone=='clavicle' else 'scapula'] for i,p in enumerate(grid['poses'])}
    else:
        incoming=Path(os.environ['QA_RETURN_FROM_15_GRID'])
        assert sha(incoming)=='52ea055ba75b84c16da98ebfd867eea35854ec651cd1cb7d09308ba94f9bec44'
        preflight=json.loads(incoming.with_name('preflight.json').read_text())
        assert preflight['gridSha256']==sha(incoming) and preflight['sameThirteenDegreeFrame'] and not preflight['solved']
        assert preflight['sourceRuns']==[48067809553,48035156884] and not preflight['productAccepted']
        grid=json.loads(incoming.read_text())
        old_grid=json.loads(forward_target.read_text())
        assert {k:v for k,v in grid.items() if k!='poses'}=={k:v for k,v in old_grid.items() if k!='poses'}
        assert grid['poses']==[dict(p,index=i) for i,p in enumerate(reversed(old_grid['poses']))]
        expected=[15-i/4 for i in range(9)]
        assert preflight['angles']==expected and [p['elev'] for p in grid['poses']]==expected
    target_path.write_bytes(incoming.read_bytes())
elif is_return13:
    assert inner_iterations==300 and stretch_strength==1000 and residual_mm==.001
    forward=Path(return13_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and not forward_report['rejected'] and not forward_report['productAccepted']
    assert forward_report['fixtureSha256']==meta['sha256'] and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['direction']=='forward' and forward_report['stretchStrength']==stretch_strength
    assert forward_report['lastAcceptedIndex']==4 and forward_report['lastAcceptedDeg']==13
    assert [(r['fromIndex'],r['index'],r['elev']) for r in forward_report['rows']]==[(0,2,12.5),(2,4,13)]
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    incoming=Path(os.environ['QA_RETURN_FROM_13_GRID'])
    assert sha(incoming)=='33c147618e2a497ffdb3e6a0b0a8482461368969ec16c18d7e5ae1a44c00c33d'
    preflight=json.loads(incoming.with_name('preflight.json').read_text())
    assert preflight['sourceRuns']==[47979225194,47954272841,47795834962]
    assert preflight['sameTwelveDegreeFrame'] and not preflight['solved']
    assert preflight['gridSha256']==sha(incoming) and preflight['seedSha256']==forward_report['rows'][-1]['sha256']
    assert preflight['primaryIndices']==[2,4,6] and preflight['fallbackIndices']==[1,3,5]
    grid=json.loads(incoming.read_text())
    old_grid=json.loads(forward_target.read_text())
    assert {**grid['poses'][0],'index':4}==old_grid['poses'][-1]
    expected=[13,12.75,12.5,12.375,12.25,12.125,12]
    target_path.write_bytes(incoming.read_bytes())
elif is_advance15:
    assert inner_iterations==300 and stretch_strength==1000 and residual_mm==.001
    forward=Path(up_to15_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and not forward_report['rejected'] and not forward_report['productAccepted']
    assert forward_report['fixtureSha256']==meta['sha256'] and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['direction']=='forward' and forward_report['stretchStrength']==stretch_strength
    assert forward_report['lastAcceptedIndex']==4 and forward_report['lastAcceptedDeg']==13
    assert [(r['fromIndex'],r['index'],r['elev']) for r in forward_report['rows']]==[(0,2,12.5),(2,4,13)]
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    incoming=Path(os.environ['QA_ADVANCE_TO_15_GRID'])
    assert sha(incoming)=='6f6cd302a2c68c099f3bb7faa1f7411c83b5dbc4d76ec3819214e36048079e74'
    preflight=json.loads(incoming.with_name('preflight.json').read_text())
    assert preflight['verifiedAuditRun']==47990770780 and preflight['sameStartPose'] and not preflight['solved']
    assert not preflight['productAccepted']
    assert preflight['gridHash']==sha(incoming) and preflight['seedHash']==forward_report['rows'][-1]['sha256']
    assert preflight['primaryIndices']==[0,2,4,6,8] and preflight['fallbackIndices']==[1,3,5,7]
    expected=[13+i/4 for i in range(9)]
    assert preflight['angles']==expected
    grid=json.loads(incoming.read_text())
    old_grid=json.loads(forward_target.read_text())
    assert {k:v for k,v in grid.items() if k!='poses'}=={k:v for k,v in old_grid.items() if k!='poses'}
    assert {**grid['poses'][0],'index':4}==old_grid['poses'][-1]
    assert [p['elev'] for p in grid['poses']]==expected
    steps=[(j,k) for i in range(0,8,2) for j,k in [(i,i+1),(i,i+2),(i+1,i+2)]]
    for bone in ['clavicle','scapula']:
        bounds=json.loads(incoming.with_name(f'rig-bound-{bone}.json').read_text())
        assert bounds['gridSha256']==sha(incoming) and bounds['bone']==bone
        assert [(r['fromIndex'],r['toIndex']) for r in bounds['rows']]==steps and bounds['intervals']==12
        assert all(0<=r['sampleMaxMm']<=r['pointBoundMm']<.05 for r in bounds['rows'])
    target_path.write_bytes(incoming.read_bytes())
elif is_advance13:
    assert inner_iterations==300 and stretch_strength==1000 and residual_mm==.001
    forward=Path(up_to13_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='f715360bf2cbb20503cf93f81e79f2f19ea897da91f468d78e00ebfde0a6871b'
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and not forward_report['rejected'] and not forward_report['productAccepted']
    assert forward_report['fixtureSha256']==meta['sha256'] and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['direction']=='forward' and forward_report['stretchStrength']==stretch_strength
    assert forward_report['lastAcceptedIndex']==2 and forward_report['lastAcceptedDeg']==12.25
    assert [r['index'] for r in forward_report['rows']]==[1,2]
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    incoming=Path(os.environ['QA_ADVANCE_TO_13_GRID'])
    assert sha(incoming)=='ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
    preflight=json.loads(incoming.with_name('preflight.json').read_text())
    assert preflight['verifiedAuditRun']==47962920611 and preflight['sameStartPose'] and not preflight['solved']
    assert preflight['gridHash']==sha(incoming) and preflight['seedHash']==forward_report['rows'][-1]['sha256']
    assert preflight['initialSteps']==[12.25,12.5,13] and preflight['bisectAt']==[12.375,12.75]
    grid=json.loads(incoming.read_text())
    old_grid=json.loads(forward_target.read_text())
    assert {k:v for k,v in grid.items() if k!='poses'}=={k:v for k,v in old_grid.items() if k!='poses'}
    assert {**grid['poses'][0],'index':2}==old_grid['poses'][-1]
    expected=[12.25,12.375,12.5,12.75,13]
    assert [p['elev'] for p in grid['poses']]==expected
    target_path.write_bytes(incoming.read_bytes())
elif is_beyond12:
    assert inner_iterations==300 and stretch_strength==1000 and residual_mm==.001
    forward=Path(beyond12_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and not forward_report['rejected'] and not forward_report['productAccepted']
    assert forward_report['fixtureSha256']==meta['sha256'] and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['direction']=='forward' and forward_report['stretchStrength']==stretch_strength
    assert forward_report['lastAcceptedIndex']==8 and forward_report['lastAcceptedDeg']==12
    assert [r['index'] for r in forward_report['rows']]==list(range(1,9))
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
    incoming=Path(os.environ['QA_BEYOND_12_GRID'])
    assert sha(incoming)=='d62a9905d0b1f2fdb3071c3f6608a1de1b458015f00bb7d22c021743f7c35c85'
    grid=json.loads(incoming.read_text())
    old_grid=json.loads(forward_target.read_text())
    assert {k:v for k,v in grid.items() if k!='poses'}=={k:v for k,v in old_grid.items() if k!='poses'}
    assert {**grid['poses'][0],'index':8}==old_grid['poses'][-1]
    assert [p['elev'] for p in grid['poses']]==[12,12.125,12.25]
    if not resume12125:
        grid['poses']=grid['poses'][:2]
    expected=[12,12.125,12.25] if resume12125 else [12,12.125]
    target_path.write_text(json.dumps(grid,indent=2)+'\n')
elif is_extension:
    expected=[10,10.25,10.5,10.75,11,11.25,11.5,11.75,12]
    forward=Path(continue_dir)
    forward_target=forward/'targets.json'
    assert sha(forward_target)=='652c1e414cab20ba391a85854c7435dc98a1033d57272f0368b1ca360cdcf673'
    forward_report=json.loads((forward/'report.json').read_text())
    assert forward_report['completed'] and forward_report['stretchStrength']==stretch_strength==1000
    assert forward_report['fixtureSha256']==meta['sha256'] and forward_report['frameGridSha256']==sha(forward_target)
    assert forward_report['seedSha256']==entry['sha256']
    assert [r['index'] for r in forward_report['rows']]==list(range(1,7))
    assert all(r['passed'] for r in forward_report['rows'])
    for row in forward_report['rows']:
        active.update(row['solver']['pathActiveCellIds'])
grid=json.loads(target_path.read_text());poses=grid['poses']
assert grid['id']==meta['id'] and [p['elev'] for p in poses]==expected
if is_extension:
    assert {**poses[0],'index':6}==json.loads(forward_target.read_text())['poses'][-1]
c=np.load(src/'reference/cage.npz');s=np.load(src/'reference/conforming.npz')
rest=c['nodes'];faces=c['sourceFaces'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
center=c['centerWorld'];scale=float(c['worldUnitsPerMm']);n=len(c['sourcePoints'])
assert np.array_equal(rest[:n],s['points'])
seed=prior_dir/entry['file']
assert sha(seed)==entry['sha256']=='b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3'
def frozen_nodes(path,index):
    with np.load(path,allow_pickle=False) as a:
        for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
            assert np.array_equal(a[k],v),k
        assert int(a['index'])==index
        return a['nodes'].copy()
join9=frozen_nodes(seed,96)
if is_return or is_extension or is_return12 or is_below10 or is_beyond12 or is_advance13 or is_return13 or is_advance15 or is_return15 or is_advance1525 or is_advance1550:
    finish=forward_report['rows'][-1]
    seed=forward/finish['file']
    assert seed.parent==forward
    assert sha(seed)==finish['sha256']==('8211943013f9c2ce8aa2b5e7aff155f15559e46ded6cf5462576d0611f740f68' if is_advance1550 else '5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040' if (is_return15 or is_advance1525) else '47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22' if (is_return13 or is_advance15) else '5d665488de75dcc24bf9df4a000edd89ebb90da8d52eaeef43c6552f7bc4b365' if is_advance13 else 'eb0c9e8fac9bdddf3adb32ef4b7df837cc7abfd6eb88f8c03ed7b9d48dea02b2' if is_below10 else '8b9d9b97cd655f02ecdd686be18c47dd341f3c952927b5f23f59616294be168a' if (is_return12 or is_beyond12) else 'd6c5d41e2a62b38d0a4e6397a034380c6894295a49d2f439b900701ca5e132c6')
    x=frozen_nodes(seed,2 if is_advance1550 else 8 if (is_return15 or is_advance1525) else 4 if (is_return13 or is_advance15) else 2 if is_advance13 else 8 if (is_return12 or is_below10 or is_beyond12) else 6)
else:
    x=join9.copy()
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be',
    'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
def pins(i):return boundary_targets(rest,fixed,classes,poses[i],center,scale)
assert np.linalg.norm(x[fixed]-pins(0),axis=1).max()<1e-9
assert metrics(solid,x)['outsideVolumeCount']==0
seedContact=contact.scan(x.astype(np.float32).astype(float),poses[0])[0]
assert max(r['maxDepthIncreaseMm'] for r in seedContact)<=.1
report=dict(stretchStrength=stretch_strength,sourceRunId=48349869494 if is_advance1550 else 48148738717 if (is_return15 or is_advance1525) else 47979225194 if (is_return13 or is_advance15) else 47954272841 if is_advance13 else 47811008886 if is_below10 else 47780876267 if (is_return12 or is_beyond12) else 47635927220 if (is_return or is_extension) else 47505719050,
    sourceReportSha256=sha((forward if (is_return or is_extension or is_return12 or is_below10 or is_beyond12 or is_advance13 or is_return13 or is_advance15 or is_return15 or is_advance1525 or is_advance1550) else prior_dir)/'report.json'),seedSha256=sha(seed),
    direction='independent-return' if (is_return or is_return12 or is_below10 or is_return13 or is_return15) else 'forward',
    equilibriumToleranceMm=residual_mm,innerIterations=inner_iterations,
    frameGridSha256=sha(target_path),fixtureSha256=meta['sha256'],seedContact=seedContact,
    productAccepted=False,continuousBoneDepthCertified=False,boneCoverage=coverage,rows=[],rejected=[],completed=False)
def save():
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
def diagnostics(a,b,cell_ids):
    ids=np.array(sorted(cell_ids),dtype=int)
    F=solid.edges(a)[ids]@solid.inverse[ids];G=solid.edges(b)[ids]@solid.inverse[ids]
    return [dict(cell=int(i),bernsteinJ=c.tolist(),
        sampledJ=[float(np.linalg.det((1-t)*f+t*g)) for t in (0,.25,.5,.75,1)],
        maxNodeDisplacementMm=float(np.linalg.norm(b[solid.tets[i]]-a[solid.tets[i]],axis=1).max()))
        for i,c,f,g in zip(ids,controls(F,G),F,G)]
save()
prior=0
if resume_return12:
    resume=Path(resume_return12)
    prior_target=resume/'targets.json'
    assert sha(prior_target)==('f36c75895a3e9573fa70baf75241ef84f573c8fd7db3dbf31e7f86c1e8b4c617' if resume_return11 else 'a86fd799dbb19bf3a973bbd834f4ef6fc646cbaad9dee15f88ecd64abfe0b516')
    old_grid=json.loads(prior_target.read_text())
    last=4 if resume_return11 else 2
    assert old_grid=={**grid,'poses':poses[:last+1]}
    report_path=resume/'report.json'
    old_return=json.loads(report_path.read_text())
    assert old_return['completed'] and old_return['lastAcceptedIndex']==last and old_return['lastAcceptedDeg']==poses[last]['elev']
    assert old_return['frameGridSha256']==sha(prior_target) and not old_return['rejected']
    for k in ('seedSha256','sourceReportSha256','fixtureSha256','stretchStrength','equilibriumToleranceMm','innerIterations','direction'):
        assert old_return[k]==report[k],k
    digests=['671be6204bd7544d1b12ea625e82180c47d9331ac8fa4da03411f1f66137acc8',
             '3cb4f7b3fb10180b9ee9640b751a319c30e040a062acbed4271e1b1affb74031']
    if resume_return11:
        digests+=['f0f67ce60caa4ee5568b78d8c21b55843c0f5ebffbb13c214e9141d917c4b024',
                  '0730dc55aa2da521f31bf36a883f712dc94e1de51a0fef8aa7235e4ed9cf4358']
    assert len(old_return['rows'])==len(digests)==last
    for i,(accepted,digest) in enumerate(zip(old_return['rows'],digests),1):
        assert accepted['passed'] and accepted['index']==i and accepted['fromIndex']==i-1 and accepted['elev']==poses[i]['elev']
        assert accepted['file']==f'accepted-{i:03d}-index-{i:03d}.npz'
        src_frame=resume/accepted['file']
        assert sha(src_frame)==accepted['sha256']==digest
        x=frozen_nodes(src_frame,i)
        assert np.linalg.norm(x[fixed]-pins(i),axis=1).max()<1e-9
        assert metrics(solid,x)['outsideVolumeCount']==0
        shutil.copyfile(src_frame,out/accepted['file'])
        active.update(accepted['solver']['pathActiveCellIds'])
        report['rows'].append(accepted)
        prior=i
    assert max(r['maxDepthIncreaseMm'] for r in contact.scan(x.astype(np.float32).astype(float),poses[prior])[0])<=.1
    report['resumedFrom']=dict(runId=(47802513316 if resume_return11 else 47795834962),reportSha256=sha(report_path),lastAcceptedIndex=prior)
    save()
    print('V077_RETURN_12_RESUME '+json.dumps(report['resumedFrom']),flush=True)
resume_dir=os.environ.get('QA_PILOT_RESUME_1025')
if resume_dir:
    assert is_extension and inner_iterations==300
    resume=Path(resume_dir)
    old_pilot=json.loads((resume/'report.json').read_text())
    resume_grid=resume/'targets.json'
    assert sha(resume_grid)==sha(target_path)=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
    for k in ('seedSha256','sourceReportSha256','fixtureSha256','frameGridSha256','stretchStrength','equilibriumToleranceMm'):
        assert old_pilot[k]==report[k],k
    assert not old_pilot['completed'] and old_pilot['lastAcceptedIndex']==1 and old_pilot['lastAcceptedDeg']==10.25
    accepted,=old_pilot['rows']
    assert accepted['passed'] and accepted['index']==1 and accepted['elev']==10.25
    assert accepted['file']=='accepted-001-index-001.npz'
    src_frame=resume/accepted['file']
    assert sha(src_frame)==accepted['sha256']=='afd2f0999a49ef5edcaec94e88f070edf2f214fa9c6d4fe1b10e3be7a2204316'
    x=frozen_nodes(src_frame,1)
    assert np.linalg.norm(x[fixed]-pins(1),axis=1).max()<1e-9
    assert metrics(solid,x)['outsideVolumeCount']==0
    assert max(r['maxDepthIncreaseMm'] for r in contact.scan(x.astype(np.float32).astype(float),poses[1])[0])<=.1
    shutil.copyfile(src_frame,out/accepted['file'])
    active.update(accepted['solver']['pathActiveCellIds'])
    prior=1
    report['rows'].append(accepted)
    report['resumedFrom']=dict(runId=47760670391,reportSha256=sha(resume/'report.json'),lastAcceptedIndex=prior,
                               previousInnerIterations=old_pilot['innerIterations'])
    save()
    print('V077_PILOT_RESUME '+json.dumps(report['resumedFrom']),flush=True)
timeout_dir=os.environ.get('QA_PILOT_RESUME_1175')
if timeout_dir:
    assert not resume_dir and is_extension and inner_iterations==300
    resume=Path(timeout_dir)
    old_report_path=resume/'report.json'
    old_pilot=json.loads(old_report_path.read_text())
    assert sha(resume/'targets.json')==sha(target_path)=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
    for k in ('seedSha256','sourceReportSha256','fixtureSha256','frameGridSha256','stretchStrength','equilibriumToleranceMm','innerIterations'):
        assert old_pilot[k]==report[k],k
    assert not old_pilot['completed'] and not old_pilot['rejected']
    assert old_pilot['resumedFrom']['runId']==47760670391
    hashes=(
              'afd2f0999a49ef5edcaec94e88f070edf2f214fa9c6d4fe1b10e3be7a2204316',
              '81a888e8d25134eb5c128eaf473ca54b3ed3cbd1b2ed2c27dde944355c423702',
              'e3907dbe81b33665148789dab2789caea6e7fe38f4979eb7e5bd50eaf6c3e969',
              'b1696fa1fe433971d8a317664db659a1351fb71746be476a7c56cf805871d2a2',
              '5ebf1bae9c8abf2ca7dc248b72d2666d09215824bb3db33865a703894a113211',
              '60bce34480c3756ac0c7e938649da07c4cae67c948001481b73e4d0041b4ec8b',
              '6e137692efe079428bcf2c234751186b895fcd15eef4c8a82405b4f097bd21b3',
    )
    assert len(old_pilot['rows'])==len(hashes)
    for i,(accepted,digest) in enumerate(zip(old_pilot['rows'],hashes),1):
        assert accepted['passed'] and accepted['index']==i and accepted['fromIndex']==i-1
        assert accepted['elev']==poses[i]['elev'] and accepted['file']==f'accepted-{i:03d}-index-{i:03d}.npz'
        src_frame=resume/accepted['file']
        assert sha(src_frame)==accepted['sha256']==digest
        x=frozen_nodes(src_frame,i)
        assert np.linalg.norm(x[fixed]-pins(i),axis=1).max()<1e-9
        assert metrics(solid,x)['outsideVolumeCount']==0
        shutil.copyfile(src_frame,out/accepted['file'])
        active.update(accepted['solver']['pathActiveCellIds'])
        report['rows'].append(accepted)
        prior=i
    assert prior==7 and poses[prior]['elev']==11.75
    assert max(r['maxDepthIncreaseMm'] for r in contact.scan(x.astype(np.float32).astype(float),poses[prior])[0])<=.1
    report['resumedFrom']=dict(runId=47764257134,reportSha256=sha(old_report_path),lastAcceptedIndex=prior,
                               previousInnerIterations=old_pilot['innerIterations'],disposition='runner-time-limit')
    save()
    print('V077_PILOT_RESUME '+json.dumps(report['resumedFrom']),flush=True)
if resume12125:
    assert prior==0 and not (resume_return12 or resume_dir or timeout_dir)
    previous=Path(resume12125)
    previous_grid=previous/'targets.json'
    assert sha(previous_grid)=='7d14d907c006e6375a1e82320558e2971ea656c6c0cab173d707dc13540710e4'
    assert json.loads(previous_grid.read_text())=={**grid,'poses':poses[:2]}
    prev_report_path=previous/'report.json'
    prev=json.loads(prev_report_path.read_text())
    assert prev['frameGridSha256']==sha(previous_grid)
    for k in ('seedSha256','sourceRunId','sourceReportSha256','fixtureSha256','direction','stretchStrength','equilibriumToleranceMm','innerIterations'):
        assert prev[k]==report[k],k
    assert prev['completed'] and prev['lastAcceptedIndex']==1 and prev['lastAcceptedDeg']==12.125 and not prev['rejected']
    accepted,=prev['rows']
    assert accepted['passed'] and accepted['fromIndex']==0 and accepted['index']==1 and accepted['elev']==12.125
    assert accepted['file']=='accepted-001-index-001.npz'
    src_frame=previous/accepted['file']
    assert sha(src_frame)==accepted['sha256']=='323b81c90b338d043928d2647ceeb7ccc757fb636cd3f4898b2966fe27ce4feb'
    for bone in ('b','scapula'):
        audit_root=Path(os.environ['QA_AUDIT_12125'])/bone
        audit_path,=audit_root.rglob('report.json')
        audit=json.loads(audit_path.read_text())
        assert audit['bone']==bone and audit['actualRigUpperBoundApplied'] and audit['allIntervalsPassed']
        assert audit['sourceRuns']==[47780876267,47934815998]
        assert audit['snapshotSha256']=={'0':sha(seed),'1':sha(src_frame)}
        row,=audit['rows']
        assert row['passed'] and row['fromDeg']==12 and row['toDeg']==12.125
        assert row['combinedCertifiedUpperMm']<=.1
    x=frozen_nodes(src_frame,1)
    assert np.linalg.norm(x[fixed]-pins(1),axis=1).max()<1e-9
    assert metrics(solid,x)['outsideVolumeCount']==0
    assert max(r['maxDepthIncreaseMm'] for r in contact.scan(x.astype(np.float32).astype(float),poses[1])[0])<=.1
    shutil.copyfile(src_frame,out/accepted['file'])
    active.update(accepted['solver']['pathActiveCellIds'])
    prior=1
    report['rows'].append(accepted)
    report['resumedFrom']=dict(runId=47934815998,fullAuditRunId=47944872645,reportSha256=sha(prev_report_path),lastAcceptedIndex=prior)
    save()
    print('V077_BEYOND12_RESUME '+json.dumps(report['resumedFrom']),flush=True)
if is_advance13:
    assert prior==0
    report['adaptiveGrid']=dict(primaryIndices=[2,4],bisectIndices=[1,3],preflightRunId=47971335191,seedAuditRunId=47962920611)
    save()
if is_return13:
    assert prior==0
    report['adaptiveGrid']=dict(primaryIndices=[2,4,6],bisectIndices=[1,3,5],preflightRunId=48035156884,seedAuditRunId=47990770780)
    save()
if is_advance15:
    assert prior==0
    report['adaptiveGrid']=dict(primaryIndices=[2,4,6,8],bisectIndices=[1,3,5,7],preflightRunId=48067809553,seedAuditRunId=47990770780)
    save()
resume145=os.environ.get('QA_RESUME_FROM_145')
resume1475=os.environ.get('QA_RESUME_FROM_1475')
assert not resume1475 or resume145
if resume145:
    assert is_advance15 and prior==0 and os.environ.get('QA_TRAP15_PREFIX')=='1'
    import trap15_audit_inputs as checked145
    resume=Path(resume145)
    source_entries,pairs=checked145.entries(forward,resume)
    assert pairs==[(0,2),(2,4),(4,6)]
    previous=json.loads((resume/'report.json').read_text())
    expected_hashes={str(i):row['sha256'] for i,(_,row) in zip((0,2,4,6),source_entries,strict=True)}
    audit_path=Path(os.environ['QA_RESUME_145_AUDIT'])
    audit_sha={}
    for bone in ['b','scapula']:
        audit_file=audit_path/bone/'report.json'
        check=json.loads(audit_file.read_text())
        assert check['bone']==bone and check['sourceRuns']==checked145.SOURCE_RUNS
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        assert check['snapshotSha256']==expected_hashes
        assert check['expectedIntervals']==[[0,2],[2,4],[4,6]]
        assert [(r['fromIndex'],r['toIndex']) for r in check['rows']]==pairs
        assert all(r['passed'] and r['combinedCertifiedUpperMm']<=.1 and r['boneDepth']['triangles']==46402
                   and r['boneDepth']['unresolvedTriangles']==0 and r['boneDepth']['violationTriangles']==0 for r in check['rows'])
        audit_sha[bone]=sha(audit_file)
    tangent_file=audit_path/'tangent'/'trap-surface-bound-15.json'
    tangent=json.loads(tangent_file.read_text())
    assert tangent['diagnosticOnly'] and not tangent['productAccepted'] and tangent['limit']==[.5,2.]
    assert [(r['fromDeg'],r['toDeg']) for r in tangent['rows']]==[(13,13.5),(13.5,14),(14,14.5)]
    assert all(r['passed'] and r['faces']==46402 and r['violations']==r['unresolved']==0 and
               .5<=r['minStretchLower']<=r['maxStretchUpper']<=2. for r in tangent['rows'])
    audit_sha['tangent']=sha(tangent_file)
    prior=6
    for directory,row in source_entries[1:]:
        src_frame=directory/row['file']
        assert src_frame.parent==directory and sha(src_frame)==row['sha256']
        frozen_nodes(src_frame,row['index'])
        shutil.copyfile(src_frame,out/src_frame.name)
        active.update(row['solver']['pathActiveCellIds'])
    directory,row=source_entries[-1]
    x=frozen_nodes(directory/row['file'],prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    report['rows']=previous['rows']
    report['rejected']=previous['rejected']
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=7
    report['boundedStageCompleted']=False
    report['resumedFrom']=dict(runId=48067963708,fullAuditRunId=48094261381,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit_sha)
    save()
    print('V077_TRAP_145_RESUME '+json.dumps(report['resumedFrom']),flush=True)
if resume1475:
    resume=Path(resume1475)
    source_entries,pairs=checked145.entries(forward,resume,stage_override=True)
    previous=json.loads((resume/'report.json').read_text())
    assert prior==6 and pairs==[(0,2),(2,4),(4,6),(6,7)]
    pins_by_index={str(i):row['sha256'] for i,(_,row) in zip((0,2,4,6,7),source_entries,strict=True)}
    assert pins_by_index['6']==report['resumedFrom']['sourceSnapshotSha256']
    assert previous['rows'][:-1]==report['rows'] and previous['rejected']==report['rejected']
    audit_path=Path(os.environ['QA_RESUME_1475_AUDIT'])
    audit_sha={}
    for bone in ['b','scapula']:
        path=audit_path/bone/'report.json'
        audit=json.loads(path.read_text())
        assert audit['bone']==bone and audit['sourceRuns']==[*checked145.SOURCE_RUNS,checked145.STAGE1475_RUN]
        assert audit['expectedIntervals']==[[6,7]] and audit['snapshotSha256']==pins_by_index
        assert audit['actualRigUpperBoundApplied'] and audit['allIntervalsPassed'] and not audit['productAccepted']
        row,=audit['rows']
        assert (row['fromIndex'],row['toIndex'])==(6,7) and row['passed'] and row['combinedCertifiedUpperMm']<=.1
        assert row['boneDepth']['triangles']==46402 and row['boneDepth']['unresolvedTriangles']==row['boneDepth']['violationTriangles']==0
        audit_sha[bone]=sha(path)
    path=audit_path/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    row,=t['rows']
    assert (row['fromDeg'],row['toDeg'])==(14.5,14.75) and row['passed'] and row['faces']==46402
    assert row['violations']==row['unresolved']==0 and .5<=row['minStretchLower']<=row['maxStretchUpper']<=2.
    audit_sha['tangent']=sha(path)
    directory,row=source_entries[-1]
    frame=directory/row['file']
    prior=7
    x=frozen_nodes(frame,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(frame,out/frame.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows']=previous['rows']
    report['rejected']=previous['rejected']
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=8
    report['resumedFrom1475']=dict(runId=48119142920,fullAuditRunId=48131255719,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit_sha)
    save()
    print('V077_TRAP_1475_RESUME '+json.dumps(report['resumedFrom1475']),flush=True)
rho_ramp=os.environ.get('QA_TRAP_RHO_RAMP')=='1'
assert not rho_ramp or resume1475 or is_advance1525 or is_advance1550
if rho_ramp or is_return15:
    report['rhoSchedule']=[300.,1000.,3000.,5000.,7500.,10000.]
    save()
if is_advance1550:
    assert prior==0
    report.update(boundedTargetIndex=2,boundedStageCompleted=False,forwardAuditRunId=48362553434,
        forwardAuditReportSha256=audits,lastAcceptedIndex=0,lastAcceptedDeg=15.25,
        adaptiveGrid=dict(primaryIndices=[2,4,6],bisectIndices=[1,3,5],preflightRunId=48368636196,seedAuditRunId=48362553434))
    save()
    print('V077_TRAP1550_SOLVER_READY '+json.dumps(dict(seedSha256=report['seedSha256'],gridSha256=report['frameGridSha256'],audit=audits)),flush=True)
resume1550=os.environ.get('QA_RESUME_FROM_1550')
assert not resume1550 or is_advance1550
if resume1550:
    import trap1550_audit_inputs as checked1550
    source=Path(resume1550)
    frames, pairs=checked1550.entries(forward,source,['4652f2a603e0e5c3cf6d9631ff18fb3656f9597420fc6ffd5876de5ee39fed5a'])
    assert pairs==[(0,2)] and prior==0
    hashes={str(i):r['sha256'] for i,(_,r) in zip((0,2),frames,strict=True)}
    audit_path=Path(os.environ['QA_RESUME_1550_AUDIT'])
    passed_audits={}
    for bone in ['b','scapula']:
        path=audit_path/bone/'report.json'
        aq=json.loads(path.read_text())
        assert aq['bone']==bone and aq['sourceRuns']==[checked1550.SEED_RUN,checked1550.SOLVE_RUN]
        assert aq['expectedIntervals']==[[0,2]] and aq['snapshotSha256']==hashes
        assert aq['actualRigUpperBoundApplied'] and aq['allIntervalsPassed'] and not aq['productAccepted']
        row,=aq['rows']
        assert (row['fromIndex'],row['toIndex'])==(0,2) and row['passed'] and row['combinedCertifiedUpperMm']<=.1
        assert row['boneDepth']['triangles']==46402 and row['boneDepth']['unresolvedTriangles']==row['boneDepth']['violationTriangles']==0
        passed_audits[bone]=sha(path)
    path=audit_path/'tangent'/'trap-surface-bound-1550.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    row,=t['rows']
    assert (row['fromDeg'],row['toDeg'])==(15.25,15.5) and row['passed'] and row['faces']==46402
    assert row['violations']==row['unresolved']==0 and .5<=row['minStretchLower']<=row['maxStretchUpper']<=2.
    passed_audits['tangent']=sha(path)
    folder,last=frames[-1]
    snapshot=folder/last['file']
    prior=2
    x=frozen_nodes(snapshot,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    assert metrics(solid,x)['outsideVolumeCount']==0
    active.update(last['solver']['pathActiveCellIds'])
    report.update(lastAcceptedIndex=prior,lastAcceptedDeg=15.5,boundedTargetIndex=4,boundedStageCompleted=False,
        resumedFrom1550=dict(runId=checked1550.SOLVE_RUN,fullAuditRunId=48386648659,lastAcceptedIndex=prior,
            sourceSnapshotSha256=last['sha256'],auditReportSha256=passed_audits))
    save()
    print('V077_TRAP1550_RESUME '+json.dumps(report['resumedFrom1550']),flush=True)
resume1575=os.environ.get('QA_RESUME_FROM_1575')
assert not resume1575 or (is_advance1550 and resume1550)
if resume1575:
    import trap1575_audit_inputs as checked1575
    source=Path(resume1575)
    frames, pairs=checked1575.entries(forward,Path(resume1550),source,['89604f5144e5d609a89fc07f43f3fb8691089059f027462fac0045f933bfe58c'])
    assert pairs==[(2,4)] and prior==2
    hashes={str(i):r['sha256'] for i,(_,r) in zip((2,4),frames,strict=True)}
    audit_path=Path(os.environ['QA_RESUME_1575_AUDIT'])
    passed_audits={}
    for bone in ['b','scapula']:
        path=audit_path/bone/'report.json'
        aq=json.loads(path.read_text())
        assert aq['bone']==bone and aq['sourceRuns']==[checked1575.PREVIOUS_RUN,checked1575.SOLVE_RUN]
        assert aq['expectedIntervals']==[[2,4]] and aq['snapshotSha256']==hashes
        assert aq['actualRigUpperBoundApplied'] and aq['allIntervalsPassed'] and not aq['productAccepted']
        row,=aq['rows']
        assert (row['fromIndex'],row['toIndex'])==(2,4) and row['passed'] and row['combinedCertifiedUpperMm']<=.1
        assert row['boneDepth']['triangles']==46402 and row['boneDepth']['unresolvedTriangles']==row['boneDepth']['violationTriangles']==0
        passed_audits[bone]=sha(path)
    path=audit_path/'tangent'/'trap-surface-bound-1575.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    row,=t['rows']
    assert (row['fromDeg'],row['toDeg'])==(15.5,15.75) and row['passed'] and row['faces']==46402
    assert row['violations']==row['unresolved']==0 and .5<=row['minStretchLower']<=row['maxStretchUpper']<=2.
    passed_audits['tangent']=sha(path)
    folder,last=frames[-1]
    snapshot=folder/last['file']
    prior=4
    x=frozen_nodes(snapshot,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    assert metrics(solid,x)['outsideVolumeCount']==0
    active.update(last['solver']['pathActiveCellIds'])
    report.update(lastAcceptedIndex=prior,lastAcceptedDeg=15.75,boundedTargetIndex=6,boundedStageCompleted=False,
        resumedFrom1575=dict(runId=checked1575.SOLVE_RUN,fullAuditRunId=48404302363,lastAcceptedIndex=prior,
            sourceSnapshotSha256=last['sha256'],auditReportSha256=passed_audits))
    save()
    print('V077_TRAP1575_RESUME '+json.dumps(report['resumedFrom1575']),flush=True)
if is_return15 or is_advance1525:
    assert prior==0
    report['boundedTargetIndex']=2 if is_advance1525 else 1
    report['boundedStageCompleted']=False
    report['forwardAuditRunId']=48160514851
    report['forwardAuditReportSha256']=audits
    report['lastAcceptedIndex']=0
    report['lastAcceptedDeg']=15
    if is_advance1525:
        report['adaptiveGrid']=dict(primaryIndices=[2],bisectIndices=[1],preflightRunId=48337266477,seedAuditRunId=48160514851)
        print('V077_TRAP1525_SOLVER_READY '+json.dumps(dict(seedSha256=report['seedSha256'],gridSha256=report['frameGridSha256'],audit=audits)),flush=True)
    save()
return15_resume=os.environ.get('QA_RETURN15_RESUME_1475')
assert not return15_resume or is_return15
checkpoint145=os.environ.get('QA_RETURN15_CHECKPOINT_145')=='1'
return15_resume145=os.environ.get('QA_RETURN15_RESUME_145')
assert not checkpoint145 or return15_resume
assert not return15_resume145 or (return15_resume and not checkpoint145)
if return15_resume:
    import trap15_audit_inputs as checked_return
    resume=Path(return15_resume)
    entries1475,segments=checked_return.return15_first(forward,resume)
    assert segments==[(0,1)]
    directory,row=entries1475[-1]
    assert row['sha256']=='0452403755121d8021989576aaac5cda73553080138fb67b41e03d6c7c1ae146'
    root=Path(os.environ['QA_RETURN15_RESUME_AUDIT'])
    return_audit_sha={}
    for bone in ['b','scapula']:
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912]
        assert check['expectedIntervals']==[[0,1]]
        assert check['snapshotSha256']=={'0':checked_return.RETURN15_SEED,'1':row['sha256']}
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])==(0,1) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        return_audit_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])==(15,14.75) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    return_audit_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=1
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows']=[row]
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=2 if checkpoint145 else 4
    report['resumedReturn1475']=dict(runId=48182411912,fullAuditRunId=48191779804,
        lastAcceptedIndex=prior,sourceSnapshotSha256=row['sha256'],auditReportSha256=return_audit_sha)
    save()
if return15_resume145:
    assert prior==1 and os.environ.get('QA_RETURN15_TO145')=='1'
    source=Path(return15_resume145)
    entries145,segments=checked_return.return15_to14(forward,source)
    assert segments==[(0,1),(1,2)] and entries145[1][1]['sha256']==report['rows'][0]['sha256']
    directory,row=entries145[-1]
    assert row['sha256']=='1701623d2f19e389f7be0e2cb884ce904ae15193dc097562d2c0db023cacb4a5'
    root=Path(os.environ['QA_RETURN15_RESUME_145_AUDIT'])
    hashes={str(i):entry['sha256'] for i,(_,entry) in enumerate(entries145)}
    audit145_sha={}
    for bone in ('b','scapula'):
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912,48209675669]
        assert check['expectedIntervals']==[[1,2]] and check['snapshotSha256']==hashes
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])==(1,2) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        audit145_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])==(14.75,14.5) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    audit145_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=2
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows'].append(row)
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=3
    report['resumedReturn145']=dict(runId=48209675669,fullAuditRunId=48217416297,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit145_sha)
    save()
return15_resume1425=os.environ.get('QA_RETURN15_RESUME_1425')
if return15_resume1425:
    assert return15_resume145 and prior==2
    source=Path(return15_resume1425)
    entries1425,segments=checked_return.return15_to14(forward,source,stage_override=3,endpoint_sha='7cc0094e49edef4610917300c1dab68a295a308775efaeaea37b29b9aefb1fa2')
    assert segments==[(0,1),(1,2),(2,3)]
    assert [entry['sha256'] for _,entry in entries1425[1:3]]==[entry['sha256'] for entry in report['rows']]
    directory,row=entries1425[-1]
    root=Path(os.environ['QA_RETURN15_RESUME_1425_AUDIT'])
    hashes={str(i):entry['sha256'] for i,(_,entry) in enumerate(entries1425)}
    audit1425_sha={}
    for bone in ('b','scapula'):
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912,48232628898]
        assert check['expectedIntervals']==[[2,3]] and check['snapshotSha256']==hashes
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])==(2,3) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        audit1425_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])==(14.5,14.25) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    audit1425_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=3
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows'].append(row)
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=4
    report['resumedReturn1425']=dict(runId=48232628898,fullAuditRunId=48240272151,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit1425_sha)
    save()
return15_resume1400=os.environ.get('QA_RETURN15_RESUME_1400')
if return15_resume1400:
    assert return15_resume1425 and prior==3
    source=Path(return15_resume1400)
    entries1400,segments=checked_return.return15_to14(forward,source,stage_override=4,endpoint_sha='552b6ffb37200144fc3347dff84fb27db4413da837eb3e76c27b6357ee31b797')
    assert segments==[(0,1),(1,2),(2,3),(3,4)]
    assert [entry['sha256'] for _,entry in entries1400[1:4]]==[entry['sha256'] for entry in report['rows']]
    directory,row=entries1400[-1]
    root=Path(os.environ['QA_RETURN15_RESUME_1400_AUDIT'])
    hashes={str(i):entry['sha256'] for i,(_,entry) in enumerate(entries1400)}
    audit1400_sha={}
    for bone in ('b','scapula'):
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912,48244153034]
        assert check['expectedIntervals']==[[3,4]] and check['snapshotSha256']==hashes
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])== (3,4) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        audit1400_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])== (14.25,14) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    audit1400_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=4
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows'].append(row)
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=5
    report['resumedReturn1400']=dict(runId=48244153034,fullAuditRunId=48252699735,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit1400_sha)
    save()
return15_resume1375=os.environ.get('QA_RETURN15_RESUME_1375')
if return15_resume1375:
    assert return15_resume1400 and prior==4
    source=Path(return15_resume1375)
    entries1375,segments=checked_return.return15_to14(forward,source,stage_override=5,endpoint_sha='b78f5eca968cbb07edb14482b40eda77551ba473536f43ec8001222ce59c3e2b')
    assert segments==[(0,1),(1,2),(2,3),(3,4),(4,5)]
    assert [entry['sha256'] for _,entry in entries1375[1:5]]==[entry['sha256'] for entry in report['rows']]
    directory,row=entries1375[-1]
    root=Path(os.environ['QA_RETURN15_RESUME_1375_AUDIT'])
    hashes={str(i):entry['sha256'] for i,(_,entry) in enumerate(entries1375)}
    audit1375_sha={}
    for bone in ('b','scapula'):
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912,48257008311]
        assert check['expectedIntervals']==[[4,5]] and check['snapshotSha256']==hashes
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])== (4,5) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        audit1375_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])== (14,13.75) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    audit1375_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=5
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows'].append(row)
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=6
    report['resumedReturn1375']=dict(runId=48257008311,fullAuditRunId=48266187161,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit1375_sha)
    save()
return15_resume1350=os.environ.get('QA_RETURN15_RESUME_1350')
if return15_resume1350:
    assert return15_resume1375 and prior==5
    source=Path(return15_resume1350)
    entries1350,segments=checked_return.return15_to14(forward,source,stage_override=6,endpoint_sha='3f256437161758f929841ecd266a098bc0b5c984ba09a5e9ae99b61ef91daaa3')
    assert segments==[(i,i+1) for i in range(6)]
    assert [entry['sha256'] for _,entry in entries1350[1:6]]==[entry['sha256'] for entry in report['rows']]
    directory,row=entries1350[-1]
    root=Path(os.environ['QA_RETURN15_RESUME_1350_AUDIT'])
    hashes={str(i):entry['sha256'] for i,(_,entry) in enumerate(entries1350)}
    audit1350_sha={}
    for bone in ('b','scapula'):
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912,48271708480]
        assert check['expectedIntervals']==[[5,6]] and check['snapshotSha256']==hashes
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])== (5,6) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        audit1350_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])== (13.75,13.5) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    audit1350_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=6
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows'].append(row)
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=7
    report['resumedReturn1350']=dict(runId=48271708480,fullAuditRunId=48282012779,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit1350_sha)
    save()
return15_resume1325=os.environ.get('QA_RETURN15_RESUME_1325')
if return15_resume1325:
    assert return15_resume1350 and prior==6
    source=Path(return15_resume1325)
    entries1325,segments=checked_return.return15_to14(forward,source,stage_override=7,endpoint_sha='ba0bfda0a32296a0b741590c64ec5274d279151578b4c03dc5042f809b82e113')
    assert segments==[(i,i+1) for i in range(7)]
    assert [entry['sha256'] for _,entry in entries1325[1:7]]==[entry['sha256'] for entry in report['rows']]
    directory,row=entries1325[-1]
    root=Path(os.environ['QA_RETURN15_RESUME_1325_AUDIT'])
    hashes={str(i):entry['sha256'] for i,(_,entry) in enumerate(entries1325)}
    audit1325_sha={}
    for bone in ('b','scapula'):
        path=root/bone/'report.json'
        check=json.loads(path.read_text())
        assert check['bone']==bone and check['sourceRuns']==[48148738717,48182411912,48286976430]
        assert check['expectedIntervals']==[[6,7]] and check['snapshotSha256']==hashes
        assert check['actualRigUpperBoundApplied'] and check['allIntervalsPassed'] and not check['productAccepted']
        part,=check['rows']
        assert (part['fromIndex'],part['toIndex'])== (6,7) and part['passed'] and part['combinedCertifiedUpperMm']<=.1
        assert part['boneDepth']['triangles']==46402 and part['boneDepth']['unresolvedTriangles']==part['boneDepth']['violationTriangles']==0
        audit1325_sha[bone]=sha(path)
    path=root/'tangent'/'trap-surface-bound-15.json'
    t=json.loads(path.read_text())
    assert t['diagnosticOnly'] and not t['productAccepted'] and t['limit']==[.5,2.]
    part,=t['rows']
    assert (part['fromDeg'],part['toDeg'])== (13.5,13.25) and part['passed'] and part['faces']==46402
    assert part['violations']==part['unresolved']==0 and .5<=part['minStretchLower']<=part['maxStretchUpper']<=2.
    audit1325_sha['tangent']=sha(path)
    file=directory/row['file']
    prior=7
    x=frozen_nodes(file,prior)
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    shutil.copyfile(file,out/file.name)
    active.update(row['solver']['pathActiveCellIds'])
    report['rows'].append(row)
    report['lastAcceptedIndex']=prior
    report['lastAcceptedDeg']=poses[prior]['elev']
    report['boundedTargetIndex']=8
    report['resumedReturn1325']=dict(runId=48286976430,fullAuditRunId=48292172650,lastAcceptedIndex=prior,
        sourceSnapshotSha256=row['sha256'],auditReportSha256=audit1325_sha)
    save()
if os.environ.get('QA_RETURN15_INPUTS_ONLY')=='1':
    assert is_return15
    assert np.linalg.norm(x[fixed]-pins(prior),axis=1).max()<1e-9
    report['inputValidationOnly']=True
    save()
    print('V077_RETURN15_INPUTS_VERIFIED '+json.dumps(dict(seedSha256=report['seedSha256'],gridSha256=report['frameGridSha256'],audit=audits)),flush=True)
    raise SystemExit(0)
pending=[8] if return15_resume1325 else [7] if return15_resume1350 else [6] if return15_resume1375 else [5] if return15_resume1400 else [4] if return15_resume1425 else [3] if return15_resume145 else ([2] if checkpoint145 else [2,4]) if return15_resume else [1] if is_return15 else [6] if resume1575 else [4] if resume1550 else [2] if (is_advance1525 or is_advance1550) else [8] if resume1475 else [7] if resume145 else [2,4,6,8] if is_advance15 else [2,4,6] if is_return13 else [2,4] if is_advance13 else list(range(prior+1,len(poses)))
experimental_scale=None
if os.environ.get('QA_TRAP15_LOCAL_STRETCH')=='1':
    assert rho_ramp and resume1475 and is_advance15 and not is_return15 and prior==7 and pending==[8]
    pair=solid.tets[:,np.asarray(list(combinations(range(4),2)))]
    rest_edges2=np.square(rest[pair[:,:,1]]-rest[pair[:,:,0]]).sum(axis=2)
    ref=solid.edges(rest)
    Q=12*(np.abs(np.linalg.det(ref))/2)**(2/3)/rest_edges2.sum(axis=1)
    assert len(Q)==80265 and np.isfinite(Q).all() and 0<Q.min()<=Q.max()<=1+1e-10
    surface_faces=set(map(tuple,np.sort(faces,axis=1)))
    candidates=solid.tets[:,np.asarray(list(combinations(range(4),3)))]
    sorted_faces=np.sort(candidates,axis=2).reshape(-1,3)
    boundary=np.fromiter((tuple(face) in surface_faces for face in sorted_faces),bool,count=len(sorted_faces)).reshape(-1,4).any(axis=1)
    cutoff=float(np.quantile(Q,.1))
    selected=np.flatnonzero(boundary&(Q<=cutoff))
    assert 0<len(selected)<=int(.102*len(Q))
    experimental_scale=np.ones(len(Q))
    experimental_scale[selected]=2.
    report['localStretchExperiment']=dict(multiplier=2.,restMeanRatioCutoff=cutoff,selection='exact boundary face and lowest rest quality decile',
        priorAuditId=48319289083,baselineRunId=48148738717,baselineOutliers=221,
        selectedCells=len(selected),selectedCellIdSha256=hashlib.sha256(selected.astype('<u4').tobytes()).hexdigest())
    save()
    print('V077_TRAP15_LOCAL_STRETCH '+json.dumps(report['localStretchExperiment']),flush=True)
while pending:
    i=pending.pop(0);clock=time.monotonic()
    trace=os.environ.get('QA_STAGE_TRACE')=='1'
    if trace:
        faulthandler.dump_traceback_later(240,repeat=True)
        print('V077_PATH_STAGE_START '+json.dumps(dict(start=prior,target=i,elev=poses[i]['elev'])),flush=True)
    initial,predictor=coupled_boundary_predictor(solid,x,pins(i),1000.)
    row=dict(fromIndex=prior,index=i,elev=poses[i]['elev'],predictor=predictor,seedActiveCells=sorted(active))
    if not np.isfinite(solid.evaluate(initial,1000.,False)[0]):
        row.update(passed=False,reason='nonpositive-predictor')
    else:
        z,detail=solve_band(solid,initial,contact=contact,target=poses[i],path_reference=x,path_cells=active,stretch_strength=stretch_strength,
                            iterations=inner_iterations,equilibrium_tolerance_mm=residual_mm,rho_schedule=report.get('rhoSchedule'),trace=trace,stretch_weight_scale=experimental_scale)
        if trace:
            print('V077_PATH_SOLVE_DONE '+json.dumps(dict(converged=detail['converged'],reason=detail['reason'])),flush=True)
        row['solver']=detail
        if not detail['converged']:
            row.update(passed=False,reason=detail['reason'])
        else:
            pin_error=float(np.linalg.norm(z[fixed]-pins(i),axis=1).max())
            crossings,_=screen(z[:n],faces)
            u=x.astype(np.float32).astype(float);v=z.astype(np.float32).astype(float)
            j=certify(solid.edges(x)@solid.inverse,solid.edges(z)@solid.inverse)
            j32=certify(solid.edges(u)@solid.inverse,solid.edges(v)@solid.inverse)
            distinct=screen_linear_motion(u[:n],v[:n],faces)
            shared=audit_shared_motion(u[:n],v[:n],faces)
            row.update(metrics(solid,z),pinErrorMm=pin_error,staticCrossingCount=len(crossings),
                continuousJ=j,storedContinuousJ=j32,distinct=distinct,shared=shared,
                constrainedCellDiagnostics=diagnostics(x,z,set(detail['pathActiveCellIds'])|active),
                maxStepMm=float(np.linalg.norm(z[:n]-x[:n],axis=1).max()))
            stored_depth=max(r['maxDepthIncreaseMm'] for r in contact.scan(v,poses[i])[0])
            row['storedVertexDepthIncreaseMm']=stored_depth
            stretches=np.linalg.svd(solid.edges(v)@solid.inverse,compute_uv=False)
            row['storedStretchCount']=int(((stretches<.5)|(stretches>2.)).any(axis=1).sum())
            row['storedPrincipalStretchRange']=[float(stretches.min()),float(stretches.max())]
            row['passed']=bool(pin_error<1e-9 and stored_depth<=.1 and not crossings and j['allElementsWithinGuard'] and j32['allElementsWithinGuard']
                and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature'])
            row['reason']='accepted-path-constrained-candidate' if row['passed'] else 'geometry-guard-failed'
    if trace: faulthandler.cancel_dump_traceback_later()
    row['seconds']=time.monotonic()-clock
    if not row['passed']:
        report['rejected'].append(row);save()
        print('V077_PATH_CONSTRAINT_REJECTED '+json.dumps(row),flush=True)
        if i-prior>1:
            pending=[prior+(i-prior)//2,i,*pending]
            continue
        break
    active.update(detail['pathActiveCellIds'])
    f=out/f"accepted-{len(report['rows'])+1:03d}-index-{i:03d}.npz"
    np.savez_compressed(f,nodes=z,rest=rest,tets=solid.tets,faces=faces,fixed=fixed,classes=classes,center=center,index=i)
    row.update(file=f.name,sha256=sha(f));report['rows'].append(row)
    x=z;prior=i
    if resume145 or is_return15 or is_advance1525 or is_advance1550:
        report['lastAcceptedIndex']=prior
        report['lastAcceptedDeg']=poses[prior]['elev']
        report['boundedStageCompleted']=prior==report['boundedTargetIndex']
    save()
    print('V077_PATH_CONSTRAINT_FRAME '+json.dumps({k:v for k,v in row.items() if k not in ('solver','distinct','shared','predictor','continuousJ','storedContinuousJ')}),flush=True)
report['lastAcceptedIndex']=prior;report['lastAcceptedDeg']=poses[prior]['elev'];report['completed']=prior==len(poses)-1
save()
print('V077_PATH_CONSTRAINT_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','rejected')}),flush=True)
if not (report['completed'] or ((resume145 or is_return15 or is_advance1550) and report['boundedStageCompleted'])):raise SystemExit(2)
if is_return:
    diff=np.linalg.norm(x[:n]-join9[:n],axis=1)
    volume_diff=np.linalg.norm(x-join9,axis=1)
    report['join9']=dict(maxSurfaceDifferenceMm=float(diff.max()),
        maxVolumeNodeDifferenceMm=float(volume_diff.max()),
        maxStoredSurfaceDifferenceMm=float(np.linalg.norm(x[:n].astype(np.float32).astype(float)-
          join9[:n].astype(np.float32).astype(float),axis=1).max()),
        guardMm=.001, passed=bool(diff.max()<=.001))
    save()
    print('V077_EDGE_RETURN_JOIN '+json.dumps(report['join9']),flush=True)
    if not report['join9']['passed']:raise SystemExit(3)
