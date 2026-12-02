"""v0.77 full repaired trapezius source pilot; fixed 3/6-degree poses.
Material-only comparison. No new attachment or bone models, no accepted
production mesh. Retain partial/failed diagnostics without promoting them.
"""
import sys,json,hashlib,time,os,subprocess
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'scripts/experimental'))
from volumetric_reference import Solid
from snapshot_names import snapshot_name
from local_band_continuation import metrics,solve_band
from surface_crossing_screen import screen

fixture=root/'tests/fixtures/v076-trap-upper-reference'
meta=json.loads((fixture/'metadata.json').read_text())
source=fixture/'solid.npz'
assert hashlib.sha256(source.read_bytes()).hexdigest()==meta['sha256']
a=np.load(source);n=len(a['sourceWeights']);muscle=meta['id']
out=Path(os.environ.get('QA_OUTPUT','test-results/v077-trap-upper-band'))
out.mkdir(parents=True,exist_ok=True)
src=out/'input';src.mkdir(exist_ok=True)
np.savez(src/(muscle+'-source.npz'),p=a['nodesWorld'][:n],faces=a['sourceFaces'],weights=a['sourceWeights'])
np.savez(src/(muscle+'-tetrahedra.npz'),nodes=a['nodesWorld'],tets=a['tets'])
(src/'targets.json').write_text(json.dumps({'id':muscle,'worldUnitsPerMm':meta['worldUnitsPerMm'],'poses':meta['poses']}))
cage=out/'reference'
subprocess.run([sys.executable,str(root/'scripts/experimental/prepare-source-cage.py'),str(src),str(cage)],check=True)
c=np.load(cage/'cage.npz')
solid=Solid(c['nodes'],c['tets'],np.flatnonzero(c['classes']>=0),element_weights=c['weights'])
faces=a['sourceFaces']
rest_cross,rest_info=screen(solid.rest[:n],faces)
report=dict(muscle=muscle,fixtureSha256=meta['sha256'],restCrossingCount=len(rest_cross),restScreen=rest_info,
            productAccepted=False,anatomicalAcceptance=False,continuousCollisionCertified=False,
            boneContactEvaluated=False,rows=[])
def save():
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('V077_TRAP_BAND '+json.dumps(report),flush=True)
save()
for pose in meta['poses']:
    t=time.monotonic()
    elev=pose['elev'];plane=pose['plane']
    subprocess.run([sys.executable,str(root/'scripts/experimental/run-conforming-reference.py'),str(cage),str(elev),str(plane),'30'],check=True)
    path=cage/(snapshot_name(elev,plane,30)+'.npz')
    with np.load(path) as s:
        assert np.array_equal(s['referenceNodes'],solid.rest)
        assert np.array_equal(s['cageTets'],solid.tets)
        initial=s['nodes'].copy()
    control_cross,control_info=screen(initial[:n],faces)
    candidate,diagnostic=solve_band(solid,initial)
    assert np.array_equal(candidate[solid.fixed],initial[solid.fixed])
    cross,cross_info=screen(candidate[:n],faces)
    local_pass=diagnostic['converged'] and metrics(solid,candidate)['outsideVolumeCount']==0
    screen_pass=not rest_cross and not cross
    row=dict(elev=elev,plane=plane,control=metrics(solid,initial),
             controlCrossingCount=len(control_cross),controlScreen=control_info,
             candidate=metrics(solid,candidate),candidateCrossingCount=len(cross),
             candidateScreen=cross_info,localVolumePassed=bool(local_pass),
             discreteNonadjacentScreenPassed=bool(screen_pass),diagnostic=diagnostic,
             fixedErrorMm=float(np.linalg.norm(candidate[solid.fixed]-initial[solid.fixed],axis=1).max(initial=0)),
             seconds=time.monotonic()-t,productAccepted=False)
    report['rows'].append(row)
    if local_pass and screen_pass:
        np.savez_compressed(out/('material-only-e'+str(elev)+'.npz'),nodes=candidate,rest=solid.rest,tets=solid.tets,faces=faces,fixed=solid.fixed)
    save()
report['materialOnlyPilotCompleted']=True
report['allDiscreteMaterialGuardsPassed']=all(r['localVolumePassed'] and r['discreteNonadjacentScreenPassed'] for r in report['rows'])
save()
