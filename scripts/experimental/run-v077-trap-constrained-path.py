"""Retry the minimum-step rejected interval with a path-volume potential.
Reuse exactly the accepted 8.15625-degree checkpoint and actual rig frames.
No mesh edits or relaxed acceptance, no product adoption.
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

stretch_strength=float(os.environ.get('QA_STRETCH','100'))
assert np.isfinite(stretch_strength) and stretch_strength>0
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=Path(os.environ['QA_INPUT']);prior_dir=Path(os.environ['QA_RESUME']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
meta=json.loads(Path('tests/fixtures/v076-trap-upper-reference/metadata.json').read_text())
pilot=json.loads((src/'report.json').read_text())
assert pilot['allDiscreteMaterialGuardsPassed'] and pilot['fixtureSha256']==meta['sha256']
old=json.loads((prior_dir/'report.json').read_text())
assert old['sourceRunId']==46894433693 and old['resumedFromRunId']==46905676608 and not old['completed']
assert old['fixtureSha256']==meta['sha256'] and old['lastAcceptedIndex']==87 and old['stepDeg']==.09375
entry=old['rows'][-1];rejection=old['rejected'][-1]
assert entry['index']==87 and entry['passed'] and rejection['fromIndex']==87 and rejection['index']==88
active=set(rejection['continuousJ']['unresolvedIds'])|set(rejection['storedContinuousJ']['unresolvedIds'])
assert active=={34375}
target_path=prior_dir/'targets.json';assert sha(target_path)==old['frameGridSha256']
grid=json.loads(target_path.read_text());poses=grid['poses']
assert grid['fixtureMatch'] and grid['stepDeg']==.09375 and grid['id']==meta['id']
assert len(poses)==97 and all(p['index']==i and p['elev']==i*.09375 and p['plane']==0 and p['backend']=='validated-field' for i,p in enumerate(poses))
c=np.load(src/'reference/cage.npz');s=np.load(src/'reference/conforming.npz')
rest=c['nodes'];faces=c['sourceFaces'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
center=c['centerWorld'];scale=float(c['worldUnitsPerMm']);n=len(c['sourcePoints'])
assert np.array_equal(rest[:n],s['points'])
seed=prior_dir/entry['file']
assert sha(seed)==entry['sha256']=='e1f47c13fa7d3415bea346c70c6ec2703631696f939ec147a8a5393534f457ce'
with np.load(seed) as a:
    for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
        assert np.array_equal(a[k],v),k
    assert int(a['index'])==87
    x=a['nodes'].copy()
coverage=json.loads(Path('scripts/experimental/contact-bone-sets.json').read_text())['models'][meta['id']]
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert bones[0]['sha256']=='f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'
contact=ActualBoneContact(s,bones,center,scale)
def pins(i):return boundary_targets(rest,fixed,classes,poses[i],center,scale)
assert np.linalg.norm(x[fixed]-pins(87),axis=1).max()<1e-9
assert metrics(solid,x)['outsideVolumeCount']==0
# Record source geometry and actual condition without assuming a mesh defect.
cell=next(iter(active));verts=solid.tets[cell];D=solid.Dm[cell]
report=dict(stretchStrength=stretch_strength,sourceRunId=46982598494,sourceReportSha256=sha(prior_dir/'report.json'),seedSha256=sha(seed),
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
prior=87;pending=[88,92,96]
while pending:
    i=pending.pop(0);clock=time.monotonic()
    initial,predictor=coupled_boundary_predictor(solid,x,pins(i),1000.)
    row=dict(fromIndex=prior,index=i,elev=poses[i]['elev'],predictor=predictor,seedActiveCells=sorted(active))
    if not np.isfinite(solid.evaluate(initial,1000.,False)[0]):
        row.update(passed=False,reason='nonpositive-predictor')
    else:
        z,detail=solve_band(solid,initial,contact=contact,target=poses[i],path_reference=x,path_cells=active,stretch_strength=stretch_strength)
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
    x=z;prior=i;save()
    print('V077_PATH_CONSTRAINT_FRAME '+json.dumps({k:v for k,v in row.items() if k not in ('solver','distinct','shared','predictor','continuousJ','storedContinuousJ')}),flush=True)
report['lastAcceptedIndex']=prior;report['lastAcceptedDeg']=poses[prior]['elev'];report['completed']=prior==96
save()
print('V077_PATH_CONSTRAINT_SUMMARY '+json.dumps({k:v for k,v in report.items() if k not in ('rows','rejected')}),flush=True)
if not report['completed']:raise SystemExit(2)
