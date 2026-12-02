"""Actual rig grid continuation for upper trapezius; no endpoint SLERP.
Each accepted frame has its own equilibrium and sampled clavicle guard.
The independent contact and interpolation audit remains necessary.
"""
import os,json,hashlib,time
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from local_band_continuation import solve_band,metrics
from material_pose import boundary_targets
from actual_bone_contact import ActualBoneContact,atlas_bones
from surface_crossing_screen import screen
from linear_volume_band import certify

src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
meta=json.loads(Path('tests/fixtures/v076-trap-upper-reference/metadata.json').read_text())
pilot=json.loads((src/'report.json').read_text())
assert pilot['allDiscreteMaterialGuardsPassed'] and pilot['fixtureSha256']==meta['sha256']
target_path=out/'targets.json';grid=json.loads(target_path.read_text());poses=grid['poses']
assert grid['fixtureMatch'] and grid['neck']==grid['axial']==0
assert grid['id']==meta['id'] and grid['worldUnitsPerMm']==meta['worldUnitsPerMm']
step=grid.get('stepDeg',.375);assert step in (.375,.1875,.09375)
end=int(9/step);stride=int(.375/step)
assert [p['index'] for p in poses]==list(range(end+1))
assert all(p['elev']==p['index']*step and p['plane']==0 and p['backend']=='validated-field' for p in poses)
c=np.load(src/'reference/cage.npz');s=np.load(src/'reference/conforming.npz')
rest=c['nodes'];faces=c['sourceFaces'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
center=c['centerWorld'];scale=float(c['worldUnitsPerMm']);n=len(c['sourcePoints'])
assert np.array_equal(rest[:n],s['points'])
coverage=json.loads(Path('scripts/experimental/contact-bone-sets.json').read_text())['models'][meta['id']]
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert bones[0]['sha256']=='f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'
contact=ActualBoneContact(s,bones,center,scale)
report=dict(sourceRunId=46894433693,fixtureSha256=meta['sha256'],frameGridSha256=hashlib.sha256(target_path.read_bytes()).hexdigest(),
    actualRigGrid=True,stepDeg=step,nominalStepDeg=.375,rangeDeg=[0,9],boneCoverage=coverage,productAccepted=False,
    allBonesValidated=False,continuousCollisionCertified=False,completed=False,rows=[],rejected=[])
def save():
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
def write_frame(x,i,seq):
    path=out/f'accepted-{seq:03d}-index-{i:03d}.npz'
    np.savez_compressed(path,nodes=x,rest=rest,tets=solid.tets,faces=faces,fixed=fixed,classes=classes,center=center,index=i)
    return dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
def pins(i):
    return boundary_targets(rest,fixed,classes,poses[i],center,scale)
assert np.max(np.linalg.norm(pins(0)-rest[fixed],axis=1))<1e-9
x=rest.copy();prior=0;seen={0:x.copy()}
resume=os.environ.get('QA_RESUME')
if resume:
    folder=Path(resume);old=json.loads((folder/'report.json').read_text())
    assert old['fixtureSha256']==meta['sha256'] and old['lastAcceptedIndex']==21 and old['acceptedCount']==21
    assert not old['completed'] and old['rejected'][-1]['continuousJ']['unresolvedIds']==[34375]
    oldgrid=json.loads((folder/'targets.json').read_text())
    assert hashlib.sha256((folder/'targets.json').read_bytes()).hexdigest()==old['frameGridSha256']
    assert oldgrid['id']==grid['id'] and oldgrid['calibrationSHA256']==grid['calibrationSHA256']
    for p in oldgrid['poses']:
        q=poses[int(p['elev']/step)]
        for key in ('a','b','elev','plane','backend'):assert p[key]==q[key],key
    prefix=[dict(old['initial'],index=0)]+old['rows']
    for entry in prefix:
        file=folder/entry['file'];assert hashlib.sha256(file.read_bytes()).hexdigest()==entry['sha256']
        with np.load(file) as snapshot:
            for key,value in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
                assert np.array_equal(snapshot[key],value),key
            i=int(int(snapshot['index'])*old['stepDeg']/step)
            assert int(snapshot['index'])==entry['index']
            z=snapshot['nodes'].copy()
        assert np.linalg.norm(z[fixed]-pins(i),axis=1).max()<1e-9
        assert metrics(solid,z)['outsideVolumeCount']==0
        seen[i]=z;prior=i;x=z
    report['resumedFromRunId']=46905676608
    report['resumeSourceReportSHA256']=hashlib.sha256((folder/'report.json').read_bytes()).hexdigest()
    report['prefixAcceptedCount']=old['acceptedCount'];report['startIndex']=prior
    # Retry the failed interval at half nominal step, then recover the nominal grid.
    sequence=[prior+stride//2,prior+stride,*range(prior+2*stride,end+1,stride)]
    assert stride>=2 and sequence[-1]==end
    report['forwardOnly']=True
else:
    report['startIndex']=0
    sequence=list(range(stride,end+1,stride))+list(range(end-stride,-1,-stride))
report['initial']=write_frame(x,prior,0);save()
pending=list(sequence);seq=0
while pending:
    i=pending.pop(0);seq+=1
    clock=time.monotonic()
    initial,predictor=coupled_boundary_predictor(solid,x,pins(i),1000.)
    row=dict(sequence=seq,fromIndex=prior,index=i,elev=poses[i]['elev'],predictor=predictor)
    if not np.isfinite(solid.evaluate(initial,1000.,False)[0]):
        row.update(reason='nonpositive-predictor',passed=False)
    else:
        z,detail=solve_band(solid,initial,contact=contact,target=poses[i])
        row['solver']=detail
        if not detail['converged']:
            row.update(reason=detail['reason'],passed=False)
        else:
            pin_error=float(np.linalg.norm(z[fixed]-pins(i),axis=1).max())
            crossings,_=screen(z[:n],faces)
            # Full continuous J on actual adjacent-frame linear interpolation.
            j=certify(solid.edges(x)@solid.inverse,solid.edges(z)@solid.inverse)
            a=x.astype(np.float32).astype(float);b=z.astype(np.float32).astype(float)
            j32=certify(solid.edges(a)@solid.inverse,solid.edges(b)@solid.inverse)
            row.update(metrics(solid,z),pinErrorMm=pin_error,staticCrossingCount=len(crossings),
                continuousJ=j,storedContinuousJ=j32,
                maxStepMm=float(np.linalg.norm(z[:n]-x[:n],axis=1).max()),
                returnToSamePoseMm=None if i not in seen else float(np.linalg.norm(z[:n]-seen[i][:n],axis=1).max()))
            row['passed']=pin_error<1e-9 and not crossings and j['allElementsWithinGuard'] and j32['allElementsWithinGuard']
            row['reason']='accepted-numerical-candidate' if row['passed'] else 'geometry-guard-failed'
    row['seconds']=time.monotonic()-clock
    if not row['passed']:
        report['rejected'].append(row);save()
        print('V077_TRAP_PATH_REJECTED '+json.dumps(row),flush=True)
        distance=abs(i-prior)
        if distance>1:
            middle=prior+(1 if i>prior else -1)*(distance//2)
            pending=[middle,i,*pending]
            continue
        break
    row.update(write_frame(z,i,len(report['rows'])+1));report['rows'].append(row)
    x=z;prior=i;seen.setdefault(i,z.copy());save()
    print('V077_TRAP_PATH_FRAME '+json.dumps({k:v for k,v in row.items() if k not in ('solver','continuousJ','storedContinuousJ','predictor')}),flush=True)
report['completed']=not pending and bool(report['rows']) and prior==sequence[-1] and report['rows'][-1]['passed']
report['lastAcceptedIndex']=prior
report['acceptedCount']=len(report['rows'])
report['neutralReturnMm']=float(np.linalg.norm(x[:n]-rest[:n],axis=1).max()) if report['completed'] and prior==0 else None
save()
print('V077_TRAP_PATH_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','rejected')}),flush=True)
if not report['completed']:raise SystemExit(2)
