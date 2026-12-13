"""Independent all-triangle bone contact for the pinned static 90-degree geometry."""
from pathlib import Path
import hashlib,json,numpy as np,trimesh
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from material_pose import boundary_targets,material_to_world

root=Path('test-results');out=root/'protected-audit';out.mkdir()
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
z=root/'protected'/'protected-0.35.npz'
data=read(z.parent/'protected-result.json')
[meta]=[x for x in data['rows'] if x['mode']==.35]
assert not meta['releaseEligible'] and meta['surfaces']['distinct']==meta['surfaces']['shared']==0
assert sha(z)==meta['archiveSha256']=='9727c41a648cdebd848904a69b3df70799d5da90187f8bac6f5aa722488c838b'
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as c:
    rest=c['nodes'];faces=c['sourceFaces'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
    scale=float(c['worldUnitsPerMm']);center=c['centerWorld'];n=len(c['sourcePoints'])
with np.load(z,allow_pickle=False) as p:
    assert float(p['angle'])==90 and np.array_equal(p['faces'],faces) and p['nodes'].dtype==np.dtype('float32')
    v=p['nodes'].astype(float)
g=root/'rig'/'targets.json'
assert sha(g)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
[pose]=[p for p in read(g)['poses'] if p['elev']==90]
assert pose['plane']==0 and np.array_equal(v[fixed],boundary_targets(rest,fixed,classes,pose,center,scale).astype('f4'))
d=screen_linear_motion(v[:n],v[:n],faces,max_depth=0)
h=audit_shared_motion(v[:n],v[:n],faces)
assert d['unresolvedCount']==0 and all(x['unresolvedCount']==0 for x in h['groups'])
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
world=material_to_world(v[:n],pose,center,scale)
reports={}
for key,label,file,digest in [('b','clavicle','FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
                 ('scapula','scapula','FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')]:
    path=Path('/tmp/upper-limb-atlas')/file
    assert sha(path)==digest
    bone=trimesh.load_mesh(path,process=True)
    assert bone.is_watertight and bone.is_winding_consistent
    bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
    def signed(q):
        lo,hi=bone.bounds
        box=np.linalg.norm(np.maximum(np.maximum(lo-q,q-hi),0),axis=1)
        value=-box
        inside=np.flatnonzero(box==0)
        for i in range(0,len(inside),128):
            ii=inside[i:i+128]
            _,dist,_=trimesh.proximity.closest_point(bone,q[ii])
            value[ii]=np.where(bone.contains(q[ii]),dist,-dist)
        return value
    b=pose[key]
    to_mm=lambda local:(local+np.asarray(b['rest'])-center)/scale
    val=screen_triangle_depth(rest[faces],world[faces],world[faces],b['q'],b['q'],b['p'],b['p'],scale,to_mm,
        signed,tolerance=.100,max_cells=2000000,relative_bound=True)
    reports[label]=val
    print('NINETY_STATIC_BONE '+json.dumps(dict(bone=label,passAllFaces=val['allTriangleDepthIntervalsWithinGuard'],
        upperMm=val['maxCertifiedUpperIncreaseMm'],unresolved=val['unresolvedCells'],
        sampledMm=val['maxObservedIncreaseMm']),allow_nan=False),flush=True)
info=dict(sourceSha256=sha(z),rigSha256=sha(g),angle=90,bones=reports,staticSurfacePassed=True,
          staticBothBonesPassed=all(x['allTriangleDepthIntervalsWithinGuard'] for x in reports.values()),
          motionCertified=False,volumeCertified=False,releaseEligible=False)
(out/'ninety-static-bones.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')

# Moving volume/surface check on an explicitly non-product candidate.
# No bone-motion claim: that would additionally require a calibrated
# swept bound over the compact path and all corresponding surfaces.
pack=root/'mass'/'reference-density-envelopes.npz'
track=root/'path'/'remesh-diagnostic-poses.npz'
assert sha(pack)=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
assert read(track.parent/'remesh-motion.json')['sourceSha256']==sha(pack)
with np.load(track,allow_pickle=False) as p:
    assert np.array_equal(p['faces'],faces) and p['angles'][-2:].tolist()==[87.5,90.0]
    start,end=[j.astype(float) for j in p['nodes'][-2:]]
with np.load(pack,allow_pickle=False) as p:
    assert np.array_equal(p['faces'],faces)
    base=p['nodes'];t=p['tets'];ratio=p['posedVolume']/p['diagnosticBalancedMass']
def edges(x):
    X=x[t]
    return (X[:,1:]-X[:,:1]).swapaxes(1,2)
inv=np.linalg.inv(edges(base))*(ratio[:,None,None]**(1/3))
aa=edges(start)@inv
def incoming(x):
    u=certify(aa,edges(x)@inv)
    d=screen_linear_motion(start[:n],x[:n],faces)
    h=audit_shared_motion(start[:n],x[:n],faces)
    return dict(estimatedVolumeUnresolved=u['unresolvedCount'],distinct=d['unresolvedCount'],
                shared=sum(i['unresolvedCount'] for i in h['groups']))
comparison=dict(angleRange=[87.5,90.],previousDiagnostic=incoming(end),
                protectedCandidate=incoming(v),boneMotionChecked=False,releaseEligible=False)
print('PROTECTED_INCOMING '+json.dumps(comparison,allow_nan=False),flush=True)
(out/'incoming.json').write_text(json.dumps(comparison,indent=2,allow_nan=False)+'\n')
