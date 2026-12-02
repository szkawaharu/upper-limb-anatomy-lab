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
assert [p['index'] for p in poses]==list(range(25))
assert all(p['elev']==p['index']*.375 and p['plane']==0 and p['backend']=='validated-field' for p in poses)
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
    actualRigGrid=True,stepDeg=.375,rangeDeg=[0,9],boneCoverage=coverage,productAccepted=False,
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
x=rest.copy();prior=0;seen={0:x.copy()};report['initial']=write_frame(x,0,0);save()
sequence=list(range(1,25))+list(range(23,-1,-1))
for seq,i in enumerate(sequence,1):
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
        break
    row.update(write_frame(z,i,seq));report['rows'].append(row)
    x=z;prior=i;seen.setdefault(i,z.copy());save()
    print('V077_TRAP_PATH_FRAME '+json.dumps({k:v for k,v in row.items() if k not in ('solver','continuousJ','storedContinuousJ','predictor')}),flush=True)
report['completed']=len(report['rows'])==len(sequence)
report['lastAcceptedIndex']=prior
report['acceptedCount']=len(report['rows'])
report['neutralReturnMm']=float(np.linalg.norm(x[:n]-rest[:n],axis=1).max()) if report['completed'] else None
save()
print('V077_TRAP_PATH_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','rejected')}),flush=True)
if not report['completed']:raise SystemExit(2)
