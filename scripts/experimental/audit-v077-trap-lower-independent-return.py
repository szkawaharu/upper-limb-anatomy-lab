"""Test an independently solved return from the new 9-degree anchor toward the old low-angle return."""
import hashlib,json,os
from pathlib import Path
import numpy as np
from actual_bone_contact import ActualBoneContact,atlas_bones
from local_band_continuation import solve_band
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
from linear_volume_band import certify, synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from surface_crossing_screen import screen
synthetic()
root=Path('test-results')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(folder,index,degree,digest):
    folder=root/folder
    row,=[a for a in json.loads((folder/'report.json').read_text())['rows'] if a['index']==index]
    p=folder/row['file']
    assert p.parent==folder and row['passed'] and row['elev']==degree and sha(p)==row['sha256']==digest
    with np.load(p,allow_pickle=False) as z:
        assert int(z['index'])==index
        return {k:z[k] for k in ('rest','faces','fixed','tets','nodes','center','classes')}
a=read('seed',92,8.625,'b586ba0e1286a0c5c74202568d1800c50c56c9c6920e4a9066f870a714ca5827')
b=read('seed',96,9,'b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3')
c=read('forward',1,9.1875,'fb39e2fe946c0b1fbd20b626126515e2c5deb23649edea48990dbed6737e5e88')
for x in (a,c):
    for k in b.keys()-{'nodes'}:assert np.array_equal(b[k],x[k]),k
p=root/'static'/'static9.npz'
rep=json.loads(p.with_suffix('.json').read_text())
assert rep['converged'] and not rep['productAccepted'] and rep['start']=='return'
with np.load(p,allow_pickle=False) as z: s=z['nodes']
rest,t,faces,fixed=(b[k] for k in ('rest','tets','faces','fixed'))
n=int(faces.max()+1);assert n==23187 and len(t)==80265
np.testing.assert_allclose(np.linalg.norm(s[:n]-b['nodes'][:n],axis=1).max(),rep['maxOriginalDeltaMm'],atol=1e-12,rtol=0)
g=json.loads((root/'waypoints'/'moving-targets.json').read_text())
assert [q['elev'] for q in g['poses']]==[8.625,8.8125,9,9.09375,9.1875]
original=json.loads((root/'forward'/'targets.json').read_text())['poses']
for i,j in ((2,0),(4,1)):
    assert {k:v for k,v in g['poses'][i].items() if k!='index'}=={k:v for k,v in original[j].items() if k!='index'}
pose={v['elev']:v for v in g['poses']}
scale=g['scale'];center=b['center']
pilot=np.load(root/'pilot/reference/cage.npz',allow_pickle=False)
assert np.array_equal(pilot['nodes'],rest) and scale==float(pilot['worldUnitsPerMm'])
solid=Solid(rest,pilot['tets'],fixed,element_weights=pilot['weights'])
assert np.array_equal(solid.tets,t)
pins=lambda deg:boundary_targets(rest,fixed,b['classes'],pose[deg],b['center'],scale)
for deg,x in ((8.625,a['nodes']),(9,s),(9.1875,c['nodes'])):
    assert np.linalg.norm(x[fixed]-pins(deg),axis=1).max()<1e-9
expected=read('old-return',92,8.625,'d2a5158f91a7ae6660a276709a4b9f77168da98475df212bd686b8e717271157')
prior9=read('extension-return',6,9,'69999547eee149bddd5bc000007a31647a1b3831c45f654fa46bc9f566a0c432')
for q in (expected,prior9):
    for k in b.keys()-{'nodes'}:assert np.array_equal(b[k],q[k]),k
delta=lambda x,y:np.linalg.norm(x-y,axis=1)
start_gap=float(delta(s[:n],prior9['nodes'][:n]).max())
np.testing.assert_allclose(start_gap,rep['maxStartDeltaMm'],rtol=0,atol=1e-12)
assert start_gap<=.001
cage_surface=np.load(root/'pilot/reference/conforming.npz',allow_pickle=False)
assert np.array_equal(cage_surface['points'],rest[:n])
x=s.copy();s=cage_surface
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be',
    'c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
pose={v['elev']:v for v in g['poses']}
out=root/'low-return';out.mkdir(parents=True,exist_ok=True)
start_guard=float(delta(x[fixed],pins(9)).max())
assert start_guard<1e-9
rows=[];active={34375}
before=9.
for deg in (8.8125,8.625):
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
    print('V077_LOW_RETURN '+json.dumps(report,allow_nan=False),flush=True)
    if not report.get('passed'):break
join=None
if before==8.625:
    ref=expected['nodes']
    raw=float(delta(x[:n],ref[:n]).max())
    stored=float(delta(x[:n].astype(np.float32).astype(float),ref[:n].astype(np.float32).astype(float)).max())
    join=dict(rawMaxMm=raw,storedMaxMm=stored,guardMm=.001,passed=max(raw,stored)<=.001)
    print('V077_LOW_RETURN_JOIN '+json.dumps(join,allow_nan=False),flush=True)
(out/'report.json').write_text(json.dumps(dict(diagnosticOnly=True,productAccepted=False,
     fullSurfaceContactChecked=False,startAnchorSha256=sha(p),startAnchorToHighReturnMaxMm=start_gap,
     independentOfStoredForwardWaypoints=True,join=join,rows=rows),indent=2)+'\n')
if not join or not join['passed']:raise SystemExit(2)
