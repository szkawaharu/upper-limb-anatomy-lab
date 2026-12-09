"""Pinned input and adaptive interval checks shared by both 15-degree audits."""
import hashlib
import itertools
import json
import os
from pathlib import Path

SEED_SHA = '47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22'
GRID_SHA = '6f6cd302a2c68c099f3bb7faa1f7411c83b5dbc4d76ec3819214e36048079e74'
SEED_GRID_SHA = 'ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
SOURCE_RUNS = [47979225194,48067963708]
STAGE1475_RUN = 48119142920
FINAL15_RUN = 48148738717
LOCAL15_RUN = 48324612731
FINAL15_BASELINE_SHA = '5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040'
ALLOWED = [(a,b) for i in range(0,8,2) for a,b in [(i,i+1),(i,i+2),(i+1,i+2)]]
ANGLES = [13+i/4 for i in range(9)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def chain(rows, rejected):
    assert rows and all(r['passed'] is True for r in rows)
    reverse_index=[r['index'] for r in rows]
    assert all(type(i) is int and 0<i<=8 for i in reverse_index)
    pairs=[(r['fromIndex'],r['index']) for r in rows]
    assert pairs==list(zip([0]+reverse_index[:-1],reverse_index))
    assert reverse_index[-1]==8 and all(pair in ALLOWED for pair in pairs)
    assert all(r['elev']==ANGLES[r['index']] for r in rows)
    split=[(i-1,i+1) for i in reverse_index if i%2]
    assert [(r['fromIndex'],r['index']) for r in rejected]==split
    assert all(r['passed'] is False for r in rejected)
    return pairs


def entries(seed,ext,*,stage_override=False):
    p,f=[json.loads((d/'report.json').read_text()) for d in (seed,ext)]
    assert p['completed'] and p['lastAcceptedIndex']==4 and p['lastAcceptedDeg']==13
    assert p['productAccepted'] is False and p['direction']=='forward'
    partial=os.environ.get('QA_TRAP15_PREFIX')=='1' and not stage_override
    stage=stage_override or os.environ.get('QA_TRAP1475_ONLY')=='1'
    final=os.environ.get('QA_TRAP15_FINAL_ONLY')=='1'
    local_trial=os.environ.get('QA_TRAP15_FINAL_LOCAL_TRIAL')=='1'
    assert not local_trial or final
    assert sum([partial,stage,final])<=1
    if final:
        assert f['completed'] and f['lastAcceptedIndex']==8 and f['lastAcceptedDeg']==15
        assert f['boundedTargetIndex']==8 and f['boundedStageCompleted'] is True
        assert f['rhoSchedule']==[300.,1000.,3000.,5000.,7500.,10000.]
        last=f['rows'][-1]
        if local_trial:
            experiment=f['localStretchExperiment']
            assert experiment['multiplier']==2 and experiment['baselineRunId']==FINAL15_RUN
            assert experiment['baselineOutliers']==221 and experiment['priorAuditId']==48319289083
            assert experiment['selection']=='exact boundary face and lowest rest quality decile'
            assert 0<experiment['selectedCells']<=8187
            pin=os.environ['QA_TRAP15_FINAL_LOCAL_SHA256']
            assert len(pin)==64 and all(c in '0123456789abcdef' for c in pin)
            assert last['sha256']==pin and pin!=FINAL15_BASELINE_SHA
            lo,hi=last['storedPrincipalStretchRange']
            assert last['storedStretchCount']<221 and lo>=0.4926907451968408 and hi<=2.1112240107378892
        else:
            assert 'localStretchExperiment' not in f and last['sha256']==FINAL15_BASELINE_SHA
        assert f['resumedFrom1475']['runId']==STAGE1475_RUN
        assert f['resumedFrom1475']['fullAuditRunId']==48131255719
        assert f['resumedFrom1475']['sourceSnapshotSha256']=='e4d298447816c0535a3edd83978887dfd6b876d5540901fe6ef6182a8d108c3b'
    elif stage:
        assert f['boundedTargetIndex']==7 and f['boundedStageCompleted'] is True
        assert f['lastAcceptedIndex']==7 and f['lastAcceptedDeg']==14.75 and f['completed'] is False
        assert f['resumedFrom']['runId']==SOURCE_RUNS[1]
        assert f['resumedFrom']['fullAuditRunId']==48094261381
        assert f['resumedFrom']['sourceSnapshotSha256']=='b989321ff8e1f988b34e0f605430014de21542007935b85ece501e1e3dbbd1c5'
    elif partial:
        assert f['completed'] is False
    else:
        assert f['completed'] and f['lastAcceptedIndex']==8 and f['lastAcceptedDeg']==15
    assert f['productAccepted'] is False and f['direction']=='forward'
    assert f['sourceRunId']==SOURCE_RUNS[0] and f['sourceReportSha256']==sha(seed/'report.json')
    assert f['fixtureSha256']==p['fixtureSha256']
    assert f['equilibriumToleranceMm']==.001 and f['innerIterations']==300 and f['stretchStrength']==1000
    assert f['adaptiveGrid']==dict(primaryIndices=[2,4,6,8],bisectIndices=[1,3,5,7],preflightRunId=48067809553,seedAuditRunId=47990770780)
    assert p['frameGridSha256']==sha(seed/'targets.json')==SEED_GRID_SHA
    assert f['frameGridSha256']==sha(ext/'targets.json')==GRID_SHA
    before,after=[json.loads((d/'targets.json').read_text()) for d in (seed,ext)]
    assert {k:v for k,v in before.items() if k!='poses'}=={k:v for k,v in after.items() if k!='poses'}
    assert before['poses'][-1]=={**after['poses'][0],'index':4}
    assert [x['elev'] for x in after['poses']]==ANGLES
    head=p['rows'][-1]
    assert head['index']==4 and head['elev']==13 and head['passed'] is True
    assert head['sha256']==f['seedSha256']==SEED_SHA
    if partial or stage:
        prefix=[(0,2,13.5),(2,4,14),(4,6,14.5)]
        rows=f['rows']
        if stage:
            assert rows[-1]['sha256']=='e4d298447816c0535a3edd83978887dfd6b876d5540901fe6ef6182a8d108c3b'
        assert [(x['fromIndex'],x['index'],x['elev']) for x in rows]==prefix+([(6,7,14.75)] if stage else [])
        assert [x['sha256'] for x in rows[:3]]==[
            '2cdc52a8cf90f75371d770a3daa37fe0d814b1b8518dec338e0600dcecde329d',
            'd30642eaba91252b5d77fac323cd731360d16e6a3107fa472dbf3d7d64d9548f',
            'b989321ff8e1f988b34e0f605430014de21542007935b85ece501e1e3dbbd1c5']
        assert all(x['passed'] is True for x in rows)
        assert len(f['rejected'])==1
        fail=f['rejected'][0]
        assert (fail['fromIndex'],fail['index'],fail['reason'],fail['passed'])==(6,8,'equilibrium-failed',False)
        pairs=[(0,2),(2,4),(4,6)]+([(6,7)] if stage else [])
    else:
        pairs=chain(f['rows'],f['rejected'])
        if final:
            assert pairs==[(0,2),(2,4),(4,6),(6,7),(7,8)]
            assert f['rows'][-2]['sha256']==f['resumedFrom1475']['sourceSnapshotSha256']
    out=[]
    for root,row in [(seed,head)]+[(ext,row) for row in f['rows']]:
        path=root/row['file']
        assert path.parent==root and sha(path)==row['sha256']
        out.append((root,row))
    return out,pairs


def selftest():
    for flags in itertools.product([False,True],repeat=4):
        idx=[0]+[j for i,split in enumerate(flags) for j in ([2*i+1,2*i+2] if split else [2*i+2])]
        rows=[dict(fromIndex=a,index=b,elev=ANGLES[b],passed=True) for a,b in zip(idx,idx[1:])]
        rejected=[dict(fromIndex=2*i,index=2*i+2,passed=False) for i,split in enumerate(flags) if split]
        assert chain(rows,rejected)==list(zip(idx,idx[1:]))
        for broken_rows,broken_rejected in [(rows[:-1],rejected),([dict(rows[0],fromIndex=1),*rows[1:]],rejected),
            (rows,[*rejected,dict(fromIndex=0,index=2,passed=False)])]:
            try:
                chain(broken_rows,broken_rejected)
            except AssertionError:
                pass
            else:
                raise AssertionError('accepted invalid coverage')
    print('V077_ADAPTIVE_AUDIT_CHAIN_SELFTEST 16 valid and 48 invalid chains')


if __name__=='__main__':
    selftest()

RETURN15_RUN=48182411912
RETURN15_GRID='52ea055ba75b84c16da98ebfd867eea35854ec651cd1cb7d09308ba94f9bec44'
RETURN15_SEED='5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040'
RETURN15_ANGLES=list(reversed(ANGLES))


def return15_first(seed,ext):
    a,b=[json.loads((d/'report.json').read_text()) for d in (seed,ext)]
    assert a['completed'] and not a['productAccepted'] and a['lastAcceptedIndex']==8 and a['lastAcceptedDeg']==15
    assert a['frameGridSha256']==sha(seed/'targets.json')==GRID_SHA
    assert b['frameGridSha256']==sha(ext/'targets.json')==RETURN15_GRID
    assert b['sourceRunId']==FINAL15_RUN and b['sourceReportSha256']==sha(seed/'report.json')
    assert b['direction']=='independent-return' and not b['productAccepted'] and not b['completed']
    assert b['boundedTargetIndex']==1 and b['boundedStageCompleted'] is True and b['lastAcceptedDeg']==14.75 and b['lastAcceptedIndex']==1
    assert b['forwardAuditRunId']==48160514851 and not b['rejected']
    assert b['fixtureSha256']==a['fixtureSha256'] and b['equilibriumToleranceMm']==.001
    assert b['stretchStrength']==1000 and b['innerIterations']==300
    assert b['rhoSchedule']==[300.,1000.,3000.,5000.,7500.,10000.]
    seedrow=a['rows'][-1]
    row,=b['rows']
    assert seedrow['passed'] and seedrow['index']==8 and seedrow['elev']==15
    assert seedrow['sha256']==b['seedSha256']==RETURN15_SEED
    assert (row['fromIndex'],row['index'],row['elev'],row['passed'])==(0,1,14.75,True)
    assert row['sha256']=='0452403755121d8021989576aaac5cda73553080138fb67b41e03d6c7c1ae146'
    for root,entry in ((seed,seedrow),(ext,row)):
        path=root/entry['file']
        assert path.parent==root and sha(path)==entry['sha256']
    return [(seed,seedrow),(ext,row)],[(0,1)]

RETURN15_TO14_RUN=48196535518
RETURN15_TO145_RUN=48209675669
RETURN15_TO1425_RUN=48232628898
RETURN15_TO1400_RUN=48244153034
RETURN15_TO1375_RUN=48257008311
RETURN15_TO1350_RUN=48271708480
RETURN15_TO1325_RUN=48286976430
RETURN15_TO1300_RUN=48297442641
RETURN15_TO1325_SHA='ba0bfda0a32296a0b741590c64ec5274d279151578b4c03dc5042f809b82e113'
RETURN15_TO1350_SHA='3f256437161758f929841ecd266a098bc0b5c984ba09a5e9ae99b61ef91daaa3'
RETURN15_TO1375_SHA='b78f5eca968cbb07edb14482b40eda77551ba473536f43ec8001222ce59c3e2b'
RETURN15_TO1400_SHA='552b6ffb37200144fc3347dff84fb27db4413da837eb3e76c27b6357ee31b797'
RETURN15_TO1425_SHA='7cc0094e49edef4610917300c1dab68a295a308775efaeaea37b29b9aefb1fa2'
RETURN15_TO145_SHA='1701623d2f19e389f7be0e2cb884ce904ae15193dc097562d2c0db023cacb4a5'
RETURN15_FIRST_SHA='0452403755121d8021989576aaac5cda73553080138fb67b41e03d6c7c1ae146'


def return15_to14(seed,ext,*,stage_override=None,endpoint_sha=None):
    a,b=[json.loads((d/'report.json').read_text()) for d in (seed,ext)]
    assert a['completed'] and not a['productAccepted'] and a['lastAcceptedDeg']==15 and a['lastAcceptedIndex']==8
    assert a['frameGridSha256']==sha(seed/'targets.json')==GRID_SHA
    assert b['frameGridSha256']==sha(ext/'targets.json')==RETURN15_GRID
    assert b['sourceRunId']==FINAL15_RUN and b['sourceReportSha256']==sha(seed/'report.json')
    assert b['direction']=='independent-return' and not b['productAccepted']
    checkpoint=os.environ.get('QA_RETURN15_TO145')=='1'
    assert stage_override in (None,3,4,5,6,7,8)
    if stage_override is not None: checkpoint=False
    stage1425=stage_override==3 or (stage_override is None and os.environ.get('QA_RETURN15_TO1425')=='1')
    stage1400=stage_override==4 or (stage_override is None and os.environ.get('QA_RETURN15_TO1400')=='1')
    stage1375=stage_override==5 or (stage_override is None and os.environ.get('QA_RETURN15_TO1375')=='1')
    stage1350=stage_override==6 or (stage_override is None and os.environ.get('QA_RETURN15_TO1350')=='1')
    stage1325=stage_override==7 or (stage_override is None and os.environ.get('QA_RETURN15_TO1325')=='1')
    stage1300=stage_override==8 or (stage_override is None and os.environ.get('QA_RETURN15_TO1300')=='1')
    assert sum((checkpoint,stage1425,stage1400,stage1375,stage1350,stage1325,stage1300))<=1
    assert b['completed'] is stage1300
    target=8 if stage1300 else 7 if stage1325 else 6 if stage1350 else 5 if stage1375 else 3 if stage1425 else 2 if checkpoint else 4
    assert b['forwardAuditRunId']==48160514851 and b['boundedTargetIndex']==target
    assert b['fixtureSha256']==a['fixtureSha256'] and b['equilibriumToleranceMm']==.001
    assert b['stretchStrength']==1000 and b['innerIterations']==300
    assert b['rhoSchedule']==[300.,1000.,3000.,5000.,7500.,10000.]
    resume=b['resumedReturn1475']
    assert resume['runId']==RETURN15_RUN and resume['fullAuditRunId']==48191779804
    assert resume['sourceSnapshotSha256']==RETURN15_FIRST_SHA and resume['lastAcceptedIndex']==1
    old=a['rows'][-1]
    assert old['passed'] and old['elev']==15 and old['index']==8
    assert old['sha256']==b['seedSha256']==RETURN15_SEED
    rows=b['rows']
    assert rows[0]['sha256']==RETURN15_FIRST_SHA
    pairs=[(r['fromIndex'],r['index']) for r in rows]
    expected=([(0,1),(1,2)],) if checkpoint else ([(0,1),(1,2),(2,4)],[(0,1),(1,2),(2,3),(3,4)])
    if stage1425:
        expected=([(0,1),(1,2),(2,3)],)
    if stage1400:
        expected=([(0,1),(1,2),(2,3),(3,4)],)
    if stage1375 or stage1350 or stage1325 or stage1300:
        expected=([(i,i+1) for i in range(target)],)
    assert pairs in expected
    if checkpoint or stage1425 or stage1400 or stage1375 or stage1350 or stage1325 or stage1300:
        assert rows[1]['sha256']==RETURN15_TO145_SHA
    if stage1425 or stage1400 or stage1375 or stage1350 or stage1325 or stage1300:
        resume145=b['resumedReturn145']
        assert resume145['runId']==RETURN15_TO145_RUN and resume145['fullAuditRunId']==48217416297
        assert resume145['sourceSnapshotSha256']==RETURN15_TO145_SHA and resume145['lastAcceptedIndex']==2
        assert set(resume145['auditReportSha256'])=={'b','scapula','tangent'}
        slot='QA_RETURN15_TO1300_SHA256' if stage1300 else 'QA_RETURN15_TO1325_SHA256' if stage1325 else 'QA_RETURN15_TO1350_SHA256' if stage1350 else 'QA_RETURN15_TO1375_SHA256' if stage1375 else 'QA_RETURN15_TO1400_SHA256' if stage1400 else 'QA_RETURN15_TO1425_SHA256'
        pin=endpoint_sha if endpoint_sha is not None else os.environ[slot]
        assert len(pin)==64 and all(c in '0123456789abcdef' for c in pin) and rows[-1]['sha256']==pin
    if stage1400 or stage1375 or stage1350 or stage1325 or stage1300:
        previous=b['resumedReturn1425']
        assert rows[2]['sha256']==previous['sourceSnapshotSha256']==RETURN15_TO1425_SHA
        assert previous['lastAcceptedIndex']==3 and previous['runId']==RETURN15_TO1425_RUN and previous['fullAuditRunId']==48240272151
        assert set(previous['auditReportSha256'])=={'b','scapula','tangent'}
    if stage1375 or stage1350 or stage1325 or stage1300:
        previous=b['resumedReturn1400']
        assert rows[3]['sha256']==previous['sourceSnapshotSha256']==RETURN15_TO1400_SHA
        assert previous['lastAcceptedIndex']==4 and previous['runId']==RETURN15_TO1400_RUN and previous['fullAuditRunId']==48252699735
        assert set(previous['auditReportSha256'])=={'b','scapula','tangent'}
    if stage1350 or stage1325 or stage1300:
        previous=b['resumedReturn1375']
        assert rows[4]['sha256']==previous['sourceSnapshotSha256']==RETURN15_TO1375_SHA
        assert previous['lastAcceptedIndex']==5 and previous['runId']==RETURN15_TO1375_RUN and previous['fullAuditRunId']==48266187161
        assert set(previous['auditReportSha256'])=={'b','scapula','tangent'}
    if stage1325 or stage1300:
        previous=b['resumedReturn1350']
        assert rows[5]['sha256']==previous['sourceSnapshotSha256']==RETURN15_TO1350_SHA
        assert previous['lastAcceptedIndex']==6 and previous['runId']==RETURN15_TO1350_RUN and previous['fullAuditRunId']==48282012779
        assert set(previous['auditReportSha256'])=={'b','scapula','tangent'}
    if stage1300:
        previous=b['resumedReturn1325']
        assert rows[6]['sha256']==previous['sourceSnapshotSha256']==RETURN15_TO1325_SHA
        assert previous['lastAcceptedIndex']==7 and previous['runId']==RETURN15_TO1325_RUN and previous['fullAuditRunId']==48292172650
        assert set(previous['auditReportSha256'])=={'b','scapula','tangent'}
    assert b['boundedStageCompleted'] is True and b['lastAcceptedIndex']==target and b['lastAcceptedDeg']==RETURN15_ANGLES[target]
    assert all(r['passed'] is True and r['elev']==RETURN15_ANGLES[r['index']] for r in rows)
    dropped=[(r['fromIndex'],r['index']) for r in b['rejected']]
    assert dropped==([(2,4)] if len(pairs)==4 and not stage1400 else []) and all(r['passed'] is False for r in b['rejected'])
    entries=[(seed,old)]+[(ext,row) for row in rows]
    for root,row in entries:
        path=root/row['file']
        assert path.parent==root and sha(path)==row['sha256']
    return entries,pairs


def return15_retarget13(entries, pairs, ext, anchor):
    """Substitute the pinned pre-existing 13-degree return entry; never promote it here."""
    if pairs!=[(i,i+1) for i in range(8)]:
        raise ValueError('Retarget requires the full independent return')
    report=json.loads((anchor/'report.json').read_text())
    old_grid=anchor/'targets.json'
    assert report['completed'] and not report['rejected'] and not report['productAccepted']
    assert report['lastAcceptedDeg']==13 and report['lastAcceptedIndex']==4 and report['sourceRunId']==47954272841
    assert sha(old_grid)==report['frameGridSha256']=='ad9ec1988f900cbc16e9e99ba069543a5d2f9d1b2d9ec6a27929a1b1e6a7f68c'
    original=json.loads(old_grid.read_text())
    reverse=json.loads((ext/'targets.json').read_text())
    assert original['worldUnitsPerMm']==reverse['worldUnitsPerMm']
    assert {**original['poses'][-1],'index':8}==reverse['poses'][-1]
    row=report['rows'][-1]
    path=anchor/row['file']
    assert row['passed'] and row['index']==4 and row['elev']==13
    assert path.parent==anchor and sha(path)==row['sha256']=='47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22'
    assert entries[-1][1]['index']==8 and entries[-1][1]['elev']==13
    print('V077_RETURN15_RETARGET13 '+json.dumps(dict(before=entries[-2][1]['sha256'],
        independent13=entries[-1][1]['sha256'], candidate13=row['sha256'],productAccepted=False)),flush=True)
    return [*entries[:-1],(anchor,dict(row,poseIndex=8))]
