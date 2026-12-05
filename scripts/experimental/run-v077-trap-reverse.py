"""Independent reverse equilibrium from verified 9-degree forward endpoint.
No reverse playback reuse; forward nodes are used only as comparison targets.
Same path/volume/contact guards; no product adoption.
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
from linear_volume_band import certify,controls
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion

profile=os.environ.get('QA_REVERSE_PROFILE','reference')
assert profile in ('reference','strong-short','strong-resume')
strong=profile!='reference'
resume=profile=='strong-resume'
start_index=87 if resume else 96
strength=1000. if strong else 100.
source_run=47505719050 if strong else 47138184333
target_index=87 if profile=='strong-short' else 0
expected_seed=('b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3' if strong else
    '7b75971f97976d3f1e05708dba2cb88bfbac2f7c85cea2b8b3d7c130cef8b7f4')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=Path(os.environ['QA_INPUT']);prior_dir=Path(os.environ['QA_RESUME']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
meta=json.loads(Path('tests/fixtures/v076-trap-upper-reference/metadata.json').read_text())
pilot=json.loads((src/'report.json').read_text())
assert pilot['allDiscreteMaterialGuardsPassed'] and pilot['fixtureSha256']==meta['sha256']
old=json.loads((prior_dir/'report.json').read_text())
assert old['sourceRunId']==46894433693 and old['resumedFromRunId']==46905676608 and not old['completed']
assert old['fixtureSha256']==meta['sha256'] and old['lastAcceptedIndex']==87 and old['stepDeg']==.09375
final_dir=Path(os.environ['QA_FINAL']);final=json.loads((final_dir/'report.json').read_text())
assert final['completed'] and final['lastAcceptedIndex']==96 and final['sourceRunId']==46982598494
assert float(final.get('stretchStrength',100.))==strength
assert final['sourceReportSha256']==sha(prior_dir/'report.json') and final['fixtureSha256']==meta['sha256']
assert [(r['fromIndex'],r['index']) for r in final['rows']]==[(87,88),(88,92),(92,96)]
entry=final['rows'][-1];assert entry['passed']
active=set(entry['solver']['pathActiveCellIds']);assert 34375 in active
target_path=prior_dir/'targets.json';assert sha(target_path)==old['frameGridSha256']
grid=json.loads(target_path.read_text());poses=grid['poses']
assert grid['fixtureMatch'] and grid['stepDeg']==.09375 and grid['id']==meta['id']
assert len(poses)==97 and all(p['index']==i and p['elev']==i*.09375 and p['plane']==0 and p['backend']=='validated-field' for i,p in enumerate(poses))
c=np.load(src/'reference/cage.npz');s=np.load(src/'reference/conforming.npz')
rest=c['nodes'];faces=c['sourceFaces'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
center=c['centerWorld'];scale=float(c['worldUnitsPerMm']);n=len(c['sourcePoints'])
assert np.array_equal(rest[:n],s['points'])
seed=final_dir/entry['file']
assert sha(seed)==entry['sha256']==expected_seed
start_seed=seed
resume_report_sha=None
if resume:
    short_dir=Path(os.environ['QA_SHORT'])
    short_path=short_dir/'report.json'
    resume_report_sha=sha(short_path)
    assert resume_report_sha=='66fa956149d4126213ce83a05bfa8852ad4c78b665d57845da92be6cb56d8188'
    short=json.loads(short_path.read_text())
    assert short['reverseProfile']=='strong-short' and short['independentReverseSolve']
    assert short['requestedSegmentCompleted'] and short['lastAcceptedIndex']==start_index
    assert short['sourceRunId']==source_run and short['sourceReportSha256']==sha(final_dir/'report.json')
    assert short['seedSha256']==expected_seed and short['frameGridSha256']==sha(target_path)
    assert [(row['fromIndex'],row['index']) for row in short['rows']]==[(96,92),(92,88),(88,87)]
    assert all(row['passed'] for row in short['rows'])
    last=short['rows'][-1]
    start_seed=short_dir/last['file']
    assert sha(start_seed)==last['sha256']=='ffad8b12c9a05366490c304644315ef53fd492781b450ae5a41d082cd3250491'
    active=set(last['solver']['pathActiveCellIds'])
    assert 34375 in active
with np.load(start_seed,allow_pickle=False) as a:
    for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
        assert np.array_equal(a[k],v),k
    assert int(a['index'])==start_index
    x=a['nodes'].copy()
coverage=json.loads(Path('scripts/experimental/contact-bone-sets.json').read_text())['models'][meta['id']]
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert bones[0]['sha256']=='f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'
contact=ActualBoneContact(s,bones,center,scale)
def pins(i):return boundary_targets(rest,fixed,classes,poses[i],center,scale)
assert np.linalg.norm(x[fixed]-pins(start_index),axis=1).max()<1e-9
assert metrics(solid,x)['outsideVolumeCount']==0
# Record source geometry and actual condition without assuming a mesh defect.
cell=34375;verts=solid.tets[cell];D=solid.Dm[cell]
report=dict(sourceRunId=source_run,stretchStrength=strength,reverseProfile=profile,requestedEndIndex=target_index,sourceReportSha256=sha(final_dir/'report.json'),seedSha256=sha(start_seed),forwardEndpointSha256=sha(seed),independentReverseSolve=True,
    resumeRunId=47509527583 if resume else None,resumeReportSha256=resume_report_sha,
    frameGridSha256=sha(target_path),fixtureSha256=meta['sha256'],sourceCell=dict(id=cell,nodes=verts.tolist(),
    fixedNodes=int(np.isin(verts,fixed).sum()),restVolumeMm3=float(solid.volumes[cell]),
    restCondition=float(np.linalg.cond(D)),seedJ=float(np.linalg.det(solid.edges(x)[cell]@solid.inverse[cell]))),
    productAccepted=False,anatomicalAcceptance=False,allBonesValidated=False,
    continuousBoneDepthCertified=False,actualJointInterpolationValidated=False,
    pathDependentNumericalRegularizer=True,boneCoverage=coverage,rows=[],rejected=[],completed=False)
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
# Compare independent reverse equilibria to immutable forward checkpoints.
prefix_dir=Path(os.environ['QA_PREFIX']);prefix=json.loads((prefix_dir/'report.json').read_text())
assert prefix['lastAcceptedIndex']==21 and prefix['acceptedCount']==21
assert old['resumeSourceReportSHA256']==sha(prefix_dir/'report.json')
forward={}
for folder,entries,scale_index in [(prefix_dir,[dict(prefix['initial'],index=0)]+prefix['rows'],4),(prior_dir,old['rows'],1),(final_dir,final['rows'],1)]:
    for e in entries:
        f=folder/e['file'];assert sha(f)==e['sha256']
        with np.load(f) as a:
            assert int(a['index'])==e['index']
            for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
                assert np.array_equal(a[k],v),k
            index=e['index']*scale_index
            z=a['nodes'].copy()
            assert np.linalg.norm(z[fixed]-pins(index),axis=1).max()<1e-9
            forward[index]=z
assert sorted(forward)==list(range(0,85,4))+[86,87,88,92,96]
prior=start_index;pending=[i for i in reversed(sorted(forward)) if target_index<=i<start_index]
report['requestedIndices']=pending.copy()
report['initial']=dict(index=start_index,sha256=sha(start_seed));save()
while pending:
    i=pending.pop(0);clock=time.monotonic()
    initial,predictor=coupled_boundary_predictor(solid,x,pins(i),1000.)
    row=dict(fromIndex=prior,index=i,elev=poses[i]['elev'],predictor=predictor,seedActiveCells=sorted(active))
    if not np.isfinite(solid.evaluate(initial,1000.,False)[0]):
        row.update(passed=False,reason='nonpositive-predictor')
    else:
        z,detail=solve_band(solid,initial,contact=contact,target=poses[i],path_reference=x,path_cells=active,stretch_strength=strength)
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
                maxStepMm=float(np.linalg.norm(z[:n]-x[:n],axis=1).max()),
                forwardComparisonMaxMm=None if i not in forward else float(np.linalg.norm(z[:n]-forward[i][:n],axis=1).max()))
            if strong:
                stored_depth=max(r['maxDepthIncreaseMm'] for r in contact.scan(v,poses[i])[0])
                row['storedVertexDepthIncreaseMm']=stored_depth
                sv=np.linalg.svd(solid.edges(v)@solid.inverse,compute_uv=False)
                row['storedStretchCount']=int(((sv<.5)|(sv>2.)).any(axis=1).sum())
                row['storedPrincipalStretchRange']=[float(sv.min()),float(sv.max())]
            row['passed']=bool(pin_error<1e-9 and row.get('storedVertexDepthIncreaseMm',0.)<=.1 and not crossings and j['allElementsWithinGuard'] and j32['allElementsWithinGuard']
                and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature'])
            row['reason']='accepted-path-constrained-candidate' if row['passed'] else 'geometry-guard-failed'
    row['seconds']=time.monotonic()-clock
    if not row['passed']:
        report['rejected'].append(row);save()
        print('V077_REVERSE_REJECTED '+json.dumps(row),flush=True)
        if prior-i>1:
            pending=[prior-(prior-i)//2,i,*pending]
            continue
        break
    active.update(detail['pathActiveCellIds'])
    f=out/f"accepted-{len(report['rows'])+1:03d}-index-{i:03d}.npz"
    np.savez_compressed(f,nodes=z,rest=rest,tets=solid.tets,faces=faces,fixed=fixed,classes=classes,center=center,index=i)
    row.update(file=f.name,sha256=sha(f));report['rows'].append(row)
    x=z;prior=i;save()
    print('V077_REVERSE_FRAME '+json.dumps({k:v for k,v in row.items() if k not in ('solver','distinct','shared','predictor','continuousJ','storedContinuousJ')}),flush=True)
report['lastAcceptedIndex']=prior;report['lastAcceptedDeg']=poses[prior]['elev'];report['completed']=prior==0
report['neutralReturnMm']=float(np.linalg.norm(x[:n]-rest[:n],axis=1).max()) if report['completed'] else None
report['requestedSegmentCompleted']=prior==target_index
report['neutralReturnGuardMm']=.001
report['neutralReturnPassed']=bool(report['completed'] and report['neutralReturnMm']<=.001)
save()
print('V077_REVERSE_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','rejected')}),flush=True)
if not report['requestedSegmentCompleted'] or (target_index==0 and not report['neutralReturnPassed']):raise SystemExit(2)
