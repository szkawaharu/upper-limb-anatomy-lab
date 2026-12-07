"""Continue the new lower return without snapping to the previous version."""
import hashlib,json,os
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
from actual_bone_contact import ActualBoneContact,atlas_bones
from local_band_continuation import solve_band
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from surface_crossing_screen import screen
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
root=Path('test-results')
pilot=root/'pilot'/'reference'
with np.load(pilot/'cage.npz',allow_pickle=False) as c:
    rest,faces,classes,center=c['nodes'],c['sourceFaces'],c['classes'],c['centerWorld']
    n=len(c['sourcePoints']);scale=float(c['worldUnitsPerMm'])
    fixed=np.flatnonzero(classes>=0)
    solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
s=np.load(pilot/'conforming.npz',allow_pickle=False)
assert np.array_equal(s['points'],rest[:n])
to_neutral=os.environ.get('QA_TO_NEUTRAL')=='1'
source=root/'mid-new'/'continue-return' if to_neutral else root/'low-new'
summary=json.loads((source/'report.json').read_text())
entry=summary['rows'][-1]['summary']
assert entry['passed'] and entry['toDeg']==(6.75 if to_neutral else 8.625)
assert (summary['join']['passesAgreement'] if to_neutral else not summary['join']['passed'])
seed=source/entry['file']
seed_sha='03d633efb3ed32c16d343d44df52476a9b2a67491e5b5f470c798c0dc3cddb8d' if to_neutral else '76d3454bc5323fe3931aec472e1cae1c25564ca4ff6c8c6783e30ce98f65b00b'
assert seed.parent==source and sha(seed)==entry['sha256']==seed_sha
with np.load(seed,allow_pickle=False) as m:x=m['nodes']
assert np.isfinite(x).all() and x.shape==rest.shape
g=json.loads((root/'continuation-targets.json').read_text());assert g['scale']==scale
angles=[i*.375 for i in range(18,-1,-1)] if to_neutral else [8.625,8.25,8.15625,8.0625,7.875,7.5,7.125,6.75]
assert [v['elev'] for v in g['poses']]==angles
pose={v['elev']:v for v in g['poses']}
pins=lambda deg:boundary_targets(rest,fixed,classes,pose[deg],center,scale)
delta=lambda x,y:np.linalg.norm(x-y,axis=1)
assert delta(x[fixed],pins(angles[0])).max()<1e-9
old=root/'neutral-old'
old_report=json.loads((old/'report.json').read_text())
row,=[v for v in old_report['rows'] if v['elev']==angles[-1]]
historical=old/row['file']
previous_sha='17cdfa7c95f1e34f34e0351b6f9cfdbe20eb58b629a108847b8cf96210ab9559' if to_neutral else 'c1317363827c74e609a75451fec44054d2ce63bb60fa41ec7cc3b2deb145d93d'
assert historical.parent==old and sha(historical)==row['sha256']==previous_sha
with np.load(historical,allow_pickle=False) as z:
    for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
        assert np.array_equal(z[k],v),k
    previous_low=z['nodes']
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be',
    'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
out=root/'continue-return';out.mkdir(parents=True,exist_ok=True)
rows=[];active={34375}
if to_neutral:
    for row in summary['rows']:active.update(row['solver']['pathActiveCellIds'])
before=angles[0]
for deg in angles[1:]:
    init,pred=coupled_boundary_predictor(solid,x,pins(deg),1000.)
    y,info=solve_band(solid,init,contact=contact,target=pose[deg],stretch_strength=1000.,
               iterations=350,equilibrium_tolerance_mm=.0002,path_reference=x,path_cells=active)
    report=dict(fromDeg=before,toDeg=deg,converged=info['converged'],reason=info['reason'],predictor=pred)
    if info['converged']:
        U,V=[q.astype(np.float32).astype(float) for q in (x,y)]
        other=screen_linear_motion(U[:n],V[:n],faces)
        shared=audit_shared_motion(U[:n],V[:n],faces)
        j=certify(solid.edges(U)@solid.inverse,solid.edges(V)@solid.inverse)
        cr,_=screen(y[:n],faces)
        dep=contact.scan(V,pose[deg])[0]
        pin=float(delta(y[fixed],pins(deg)).max())
        depth=max(d['maxDepthIncreaseMm'] for d in dep)
        good=bool(pin<1e-9 and depth<=.1 and not cr and j['allElementsWithinGuard'] and
              other['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature'])
        report.update(vertexDepthIncreaseMm=depth,pinErrorMm=pin,surfaceCrossingCount=len(cr),
           volumeUnresolved=j['unresolvedCount'],distinctUnresolved=other['unresolvedCount'],
           sharedUnresolved=sum(v['unresolvedCount'] for v in shared['groups']),passed=good)
        if good:
            f=out/f'return-{deg}.npz';np.savez_compressed(f,nodes=y)
            report.update(file=f.name,sha256=sha(f));x=y;before=deg
            active.update(info['pathActiveCellIds'])
    rows.append(dict(summary=report,solver=info))
    print('V077_CONTINUED_RETURN '+json.dumps(report,allow_nan=False),flush=True)
    if not report.get('passed'):break
join=None
if before==angles[-1]:
    raw=float(delta(x[:n],previous_low[:n]).max())
    stored=float(delta(x[:n].astype(np.float32).astype(float),
                      previous_low[:n].astype(np.float32).astype(float)).max())
    join=dict(comparisonAngle=before,rawMaxMm=raw,storedMaxMm=stored,guardMm=.001,passesAgreement=max(raw,stored)<=.001)
    if to_neutral:
        join['rawNeutralRestMaxMm']=float(delta(x[:n],rest[:n]).max())
        join['storedNeutralRestMaxMm']=float(delta(x[:n].astype(np.float32).astype(float),rest[:n]).max())
        join['passesNeutralRest']=max(join['rawNeutralRestMaxMm'],join['storedNeutralRestMaxMm'])<=.001
    print('V077_CONTINUED_RETURN_JOIN '+json.dumps(join,allow_nan=False),flush=True)
(out/'report.json').write_text(json.dumps(dict(productAccepted=False,seedSha256=sha(seed),
  qualifiesEntireReturn=False,fullSurfaceContactChecked=False,angles=angles,rows=rows,join=join),indent=2)+'\n')
if not join or (to_neutral and not (join['passesAgreement'] and join['passesNeutralRest'])):raise SystemExit(2)
