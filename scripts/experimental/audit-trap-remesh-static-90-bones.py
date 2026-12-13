"""Independent all-triangle bone contact for the pinned static 90-degree geometry."""
from pathlib import Path
import hashlib,json,numpy as np,trimesh
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from material_pose import boundary_targets,material_to_world

root=Path('test-results');out=root/'static-90-bones';out.mkdir()
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
z=root/'candidate'/'ninety-shape-only.npz'
meta=read(z.parent/'separation.json')
assert meta['acceptedForStaticSeparation'] and not meta['volumeCertified'] and not meta['releaseEligible']
assert sha(z)==meta['archiveSha256']=='0c5bc8dfe5c70a5847acf99ec3a24ca376b082f9001195ce00359656ee4dffb7'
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
