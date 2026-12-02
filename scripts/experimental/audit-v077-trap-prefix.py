"""Independent full-surface audit of immutable accepted v0.77 forward prefix.
The source path stopped at 7.875 degrees; never certify the rejected pose.
Float32 stored vertices and linear interpolation, not arbitrary joint motion.
"""
import os,json,hashlib
from pathlib import Path
import numpy as np
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
from volumetric_reference import Solid
src=Path(os.environ['QA_PREFIX']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
r=json.loads((src/'report.json').read_text())
assert r['lastAcceptedIndex']==21 and r['acceptedCount']==21 and not r['completed']
assert r['fixtureSha256']=='24cc44d68a844dae771a9916ea5d9ec1cadf6e1628aa999546a205ba83651739'
entries=[dict(r['initial'],index=0)]+r['rows']
assert [e['index'] for e in entries]==list(range(22))
old=None;rows=[];solid=None
result=dict(sourceRunId=46905676608,sourceReportSHA256=hashlib.sha256((src/'report.json').read_bytes()).hexdigest(),rows=rows,
    rangeDeg=[0,7.875],stepDeg=.375,storage='float32',productAccepted=False,
    exactArithmeticCertified=False,actualJointInterpolationValidated=False,boneMotionCertified=False)
for e in entries:
    file=src/e['file'];assert hashlib.sha256(file.read_bytes()).hexdigest()==e['sha256']
    with np.load(file) as a:
        rest=a['rest'];faces=a['faces'];z=a['nodes'].astype(np.float32).astype(float)
        assert int(a['index'])==e['index']
        if solid is None:
            solid=Solid(rest,a['tets'],a['fixed']);original_faces=faces.copy()
        else:
            assert np.array_equal(rest,solid.rest) and np.array_equal(a['tets'],solid.tets)
            assert np.array_equal(a['fixed'],solid.fixed) and np.array_equal(faces,original_faces)
    if old is not None:
        j=certify(solid.edges(old)@solid.inverse,solid.edges(z)@solid.inverse)
        distinct=screen_linear_motion(old,z,faces)
        shared=audit_shared_motion(old,z,faces)
        row=dict(fromIndex=e['index']-1,toIndex=e['index'],volume=j,distinct=distinct,shared=shared,
            passed=j['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature'])
        rows.append(row)
        print('V077_PREFIX_AUDIT '+json.dumps(dict(toDeg=e['index']*.375,volumeUnresolved=j['unresolvedCount'],
            distinctUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']),passed=row['passed'])),flush=True)
        (out/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    old=z
assert len(rows)==21
result['allStoredLinearIntervalsPassed']=all(v['passed'] for v in rows)
(out/'report.json').write_text(json.dumps(result,indent=2)+'\n')
print('V077_PREFIX_SUMMARY '+json.dumps({k:v for k,v in result.items() if k!='rows'}),flush=True)
if not result['allStoredLinearIntervalsPassed']:raise SystemExit(2)
