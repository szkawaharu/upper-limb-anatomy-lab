"""Resume at verified 41 degrees and solve coupled neighboring volume constraints."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
from bounded_tet_volume import make_volume_corrector
from native_tet_strain import improve
from active_tet_volume import repair_active_volume
from coupled_tet_adaptive import repair_coupled_volume
from actual_bone_contact import ActualBoneContact,atlas_bones

items=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
fixture=items/'pilot/reference'
c=np.load(fixture/'cage.npz',allow_pickle=False)
s=np.load(fixture/'conforming.npz',allow_pickle=False)
rest=c['nodes']; faces=c['sourceFaces']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
scale=float(c['worldUnitsPerMm']); center=c['centerWorld']; n=len(c['sourcePoints'])
assert scale==.00555 and n==23187 and len(faces)==46402 and np.array_equal(rest[:n],s['points'])
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)

root=items/'wide-rig'
gridfile=root/'targets.json'
grid_sha=sha(gridfile)
assert grid_sha=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
grid=read(gridfile); ps=grid['poses'][:31]
assert grid['worldUnitsPerMm']==scale and [q['elev'] for q in ps]==[30+i/2 for i in range(31)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    a=read(root/f'rig-bound-{label}.json')
    assert a['bone']==label and a['gridSha256']==grid_sha
    assert all(a['poses'][str(i)]==pose[key] for i,pose in enumerate(ps))
    reserve[key]=[round(float(np.ceil(z['pointBoundMm']*1000)/1000),3) for z in a['rows'][:30]]
    assert len(reserve[key])==30 and max(reserve[key])<.05
outfile=items/'outbound/bridge-16-30-outbound.npz'
assert sha(outfile)=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
with np.load(outfile,allow_pickle=False) as f:
    assert f['angles'][-1]==30 and np.array_equal(faces,f['faces'])
    seed=f['nodes'][-1].copy()
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.linalg.norm(seed[fixed]-pins(ps[0]),axis=1).max()<1e-8
J,correct=make_volume_corrector(solid,acceptance_margin=.00015)
F=lambda z:solid.edges(z.astype('f4').astype(float))@solid.inverse
bad=lambda j:int(((j<.95)|(j>1.05)).sum())
def report(z):
    A=F(z); j=np.linalg.det(A); s=np.linalg.svd(A,compute_uv=False)
    return dict(nonpositive=int((j<=1e-9).sum()),outsideFloat32=bad(j),minJ=float(j.min()),maxJ=float(j.max()),
                minStretch=float(s[:,-1].min()),maxStretch=float(s[:,0].max()),
                extremeCount=int(((s[:,-1]<.2)|(s[:,0]>5)).sum()))
area=items/'wide-study';area.mkdir(exist_ok=True)
state={'gridSha256':grid_sha,'startSha256':sha(outfile),'acceptedForRelease':False,'variants':[]}

old=items/'previous'
prior_summary=read(old/'wide-study.json')
record,=[v for v in prior_summary['variants'] if v['mode']=='strain-aware']
assert prior_summary['gridSha256']==grid_sha and record['lastDegree']==41
assert record['rows'][-1]['elev']==41.5 and not record['rows'][-1]['canSeedNextDiagnostic']
path=old/record['file']
assert path.parent==old and sha(path)==record['sha256']=='28a9421272d72c95c6030cf031582ee9fc2e30806ff05bea71b608cdefcbafa0'
with np.load(path,allow_pickle=False) as data:
    assert np.array_equal(data['faces'],faces) and np.array_equal(data['angles'],[p['elev'] for p in ps[:23]])
    previous=data['nodes'].copy()
assert np.array_equal(previous[0],seed)
assert np.linalg.norm(previous[-1][fixed]-pins(ps[22]),axis=1).max()<1e-8
for mode in ('strain-aware',):
    prior=previous[-1].copy(); packed=list(previous.copy())
    v=dict(mode=mode,baseline=report(seed),inheritedThrough=41,inheritedShapeSha256=sha(path),rows=list(record['rows'][:-1]))
    state['variants'].append(v)
    for i,pose in enumerate(ps[23:],23):
        target=pins(pose)
        predict,_=coupled_boundary_predictor(solid,prior,target,1000.)
        assert np.array_equal(predict[fixed],target)
        z=predict
        j=J(z)
        if j.min()>1e-9 and ((j<.95015)|(j>1.04985)).any():
            for cap in (.20,.45):
                a,h=correct(predict,cap)
                if bad(np.linalg.det(F(a)))<=bad(np.linalg.det(F(z))):z=a
                if bad(np.linalg.det(F(z)))==0:break
        active=[]
        if bad(np.linalg.det(F(z)))!=0 and np.linalg.det(F(z)).min()>1e-9:
            z,active=repair_active_volume(solid,z)
        coupled=None
        if bad(np.linalg.det(F(z)))!=0 and np.linalg.det(F(z)).min()>1e-9:
            z,coupled=repair_coupled_volume(solid,z)
        before=report(z); updates=[]
        if mode=='strain-aware' and before['nonpositive']==0 and before['outsideFloat32']==0:
            candidate,hist=improve(solid,z)
            after=report(candidate)
            if after['maxStretch']<=before['maxStretch'] and after['minStretch']>=before['minStretch'] and after['extremeCount']<=before['extremeCount']:
                z=candidate;updates=hist
        assert np.array_equal(z[fixed],target)
        info=report(z)
        probes=contact.scan(z,pose)[0]
        passed=bool(not info['nonpositive'] and not info['outsideFloat32'] and
                    max(b['maxDepthIncreaseMm'] for b in probes)<.05)
        row=dict(index=i,elev=pose['elev'],mode=mode,**info,preRelief=before,reliefIterations=len(updates),activeRepair=active,coupledRepair=coupled,
                 pointContact=probes,canSeedNextDiagnostic=passed,rigReserve={k:v[i-1] for k,v in reserve.items()})
        v['rows'].append(row)
        print('EDGE_WIDE_SHAPE '+json.dumps(row),flush=True)
        if not passed:
            fail=area/f'failed-{mode}.npz'
            np.savez_compressed(fail,nodes=z,index=i)
            row['failedShapeSha256']=sha(fail)
            break
        packed.append(z.copy());prior=z
    file=area/f'41-45-{mode}.npz'
    np.savez_compressed(file,nodes=np.asarray(packed[22:]),faces=faces,angles=[p['elev'] for p in ps[22:len(packed)]])
    v.update(archiveStartsAt=41,lastDegree=ps[len(packed)-1]['elev'],file=file.name,sha256=sha(file))
    (area/'wide-study.json').write_text(json.dumps(state,indent=2)+'\n')
