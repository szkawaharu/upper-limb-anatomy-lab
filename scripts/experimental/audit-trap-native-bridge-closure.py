"""Close the fixed-pin 30-to-16 return without snapping to the outbound pose."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
from bounded_tet_volume import make_volume_corrector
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
bridge=items/'rig-bound'
grid_path=bridge/'targets.json'
grid_sha=sha(grid_path)
assert grid_sha=='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
grid=read(grid_path)
poses=grid['poses']
assert grid['worldUnitsPerMm']==scale and [grid['neck'],grid['axial']]==[0,0]
assert [q['elev'] for q in poses]==[16.+i/2 for i in range(29)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    bounds=read(bridge/f'rig-bound-{label}.json')
    assert bounds['bone']==label and bounds['gridSha256']==grid_sha
    assert bounds['quaternionAndFieldFloatingPointExact'] is False
    assert [(q['fromIndex'],q['toIndex']) for q in bounds['rows']]==[(i,i+1) for i in range(28)]
    assert all(bounds['poses'][str(i)]==pose[key] for i,pose in enumerate(poses))
    reserve[key]=[float(np.ceil(q['pointBoundMm']*1000)/1000) for q in bounds['rows']]
    assert all(0<r<.05 for r in reserve[key])
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)


f=items/'return-study'
prev=read(f/'return-report.json')
assert prev['frameGridSha256']==grid_sha and prev['lastDegree']==16 and len(prev['rows'])==28
assert all(x['canSeedNextDiagnostic'] and x['outsideFloat32']==0 for x in prev['rows'])
op,rp=f/'bridge-16-30-outbound.npz',f/'bridge-30-16-return.npz'
assert sha(op)==prev['outboundIntegratedSha256']=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
assert sha(rp)==prev['returnShapesSha256']
deg=[p['elev'] for p in poses]
def seq(p,a):
    with np.load(p,allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'],a)
        r=z['nodes'].copy()
    assert r.shape==(29,len(rest),3) and np.isfinite(r).all()
    return r
O=seq(op,deg)
R=seq(rp,list(reversed(deg)))
assert np.array_equal(R[0],O[-1]) and not np.array_equal(R[-1],O[0])
l=items/'short-return'
archive=read(l/'volume-16-return.json')
mid=l/'volume-15875-return.npz'
assert sha(mid)==archive['midpointSha256']=='503b5b8fe31a4564db4d40643cc98b8b0c327026ae40abf0af65a801e0371eb6'
assert archive['midDeg']==15.875 and archive['midpointOutsideVolume']==0
with np.load(mid,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces)
    low=z['nodes'].copy()
J,correct=make_volume_corrector(solid,acceptance_margin=.00015)
from linear_volume_band import certify
area=items/'closed-return';area.mkdir(exist_ok=True)
state=dict(frameGridSha256=grid_sha,openReturnSha256=sha(rp),outboundSha256=sha(op),
           equilibriumCertified=False,continuousBoneAndSelfCertified=False,productAccepted=False,variants=[])
def update():
    (area/'closure-report.json').write_text(json.dumps(state,indent=2)+'\n')
def storage(x):return x.astype('f4').astype(float)
def F(z):return solid.edges(storage(z))@solid.inverse
def outside(matrix):
    jj=np.linalg.det(matrix)
    return int(((jj<.95)|(jj>1.05)).sum())
def stats(d):
    t=np.linalg.norm(d[:n],axis=1)
    return {'p95':float(np.quantile(t,.95)),'max':float(t.max())}
for label in ('quintic','early-quintic'):
    frames=[]
    rows=[]
    state['variants'].append(dict(label=label,rows=rows))
    for k,pose in enumerate(reversed(poses)):
        t=k/28. if label=='quintic' else min(k/24.,1.)
        weight=t**3*(10+t*(-15+6*t))
        source=R[k].copy() if k==0 else O[-1-k].copy() if weight==1 or k==28 else (1-weight)*R[k]+weight*O[-1-k]
        assert np.linalg.norm(source[fixed]-pins(pose),axis=1).max()<1e-8
        z=source
        if k not in (0,28) and outside(F(source)) and np.linalg.det(F(source)).min()>0:
            alt,steps=correct(source,.08)
            assert np.array_equal(alt[fixed],source[fixed])
            if outside(F(alt))<outside(F(source)):z=alt
        ff=F(z); cov=contact.scan(z,pose)[0] if k in (0,7,14,21,28) else None
        sv=np.linalg.svd(ff,compute_uv=False)
        row=dict(elev=pose['elev'],blendWeight=float(weight),outsideFloat32=outside(ff),
                 maxCorrectionMm=float(np.linalg.norm(z-source,axis=1).max()),
                 maxStretch=float(sv.max()),minStretch=float(sv.min()),
                 surfaceDeltaVsOutboundMm=stats(z-O[-1-k]),pointContact=cov)
        if frames:
            bound=certify(F(frames[-1]),ff)
            row.update(pathVolumePass=bound['allElementsWithinGuard'],pathVolumeUnresolvedIds=bound['unresolvedIds'])
        frames.append(z)
        rows.append(row)
    assert np.array_equal(frames[0],O[-1]) and np.array_equal(frames[-1],O[0])
    file=area/f'closed-{label}.npz'
    np.savez_compressed(file,nodes=np.asarray(frames),faces=faces,angles=list(reversed(deg)))
    sm=dict(file=file.name,sha256=sha(file),allSnapshotVolumes=all(x['outsideFloat32']==0 for x in rows),
            allSweptVolume=all(x['pathVolumePass'] for x in rows[1:]),
            startExact=True,endExact=True,
            seam16DerivativeMismatchMmPerDegree=stats((frames[-1]-frames[-2])/.5-(low-frames[-1])/.125),
            seam30DerivativeMismatchMmPerDegree=stats((O[-2]-O[-1])/.5-(frames[1]-frames[0])/.5),
            mostCorrectionMm=max(x['maxCorrectionMm'] for x in rows),
            peakStretch=max(x['maxStretch'] for x in rows),
            rejectedIntervals=[x['elev'] for x in rows[1:] if not x['pathVolumePass']])
    state['variants'][-1].update(sm)
    print('EDGE_CLOSED_RETURN '+json.dumps({'label':label,**sm}),flush=True)
    update()
