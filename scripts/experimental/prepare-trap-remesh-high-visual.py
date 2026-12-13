"""Prepare exact candidate frames for same-model visual comparison; not a release."""
from pathlib import Path
import hashlib,json,numpy as np
from material_pose import boundary_targets,material_to_world,material_to_bone
from actual_bone_contact import atlas_bones

r=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
out=r/'remesh-visual-metadata';out.mkdir()
material=r/'material'/'reference-density-envelopes.npz'
assert sha(material)=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
src=r/'remesh'
info=read(src/'remesh-motion.json')
assert info['diagnostic'] and not info['releaseEligible'] and info['sourceSha256']==sha(material)
file=src/'remesh-diagnostic-poses.npz'
with np.load(file,allow_pickle=False) as z:
    nodes=z['nodes']; angles=z['angles']; faces=z['faces']
with np.load(material,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces) and np.array_equal(z['nodes'].astype('f4'),nodes[0])
    core=np.flatnonzero(z['classes']>=0)
assert angles[0]==45 and angles[-1]==90
c=np.load(r/'pilot/reference/cage.npz',allow_pickle=False)
s=np.load(r/'pilot/reference/conforming.npz',allow_pickle=False)
rest=c['nodes'];classes=c['classes'];fixed=np.flatnonzero(classes>=0)
scale=float(c['worldUnitsPerMm']);center=c['centerWorld'];n=len(c['sourcePoints'])
assert np.array_equal(fixed,core) and np.array_equal(c['sourceFaces'],faces)
rg=r/'wide-ninety/targets.json'
assert sha(rg)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
poses={p['elev']:p for p in read(rg)['poses']}
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert len(s['points'])==n and np.array_equal(rest[:n],s['points'])
baseline=[b['query'](s['points'])[0] for b in bones]
visual=[]
for angle in (45.,55.,75.,90.):
    [ix]=np.flatnonzero(angles==angle)
    v=nodes[ix]
    p=poses[angle]
    target=boundary_targets(rest,fixed,classes,p,center,scale)
    assert np.array_equal(v[fixed],target.astype('f4'))
    world=material_to_world(v[:n].astype(float),p,center,scale)
    entry=dict(id='remesh-'+str(int(angle)),angle=angle,releaseEligible=False,
               sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
    visual.append(entry)
    (r/f"trajectory-{entry['id']}.json").write_text(json.dumps({**entry,'pts':world.tolist(),
        'faces':faces.ravel().tolist()},separators=(',',':')))
    # Contact audit uses the unchanged source ordering of the surface.
    contacts=[]
    for bone,initial in zip(bones,baseline):
        R,t=material_to_bone(p,bone['key'],center,scale)
        depth,_,inside=bone['query'](v[:n].astype(float)@R+t)
        increase=depth-initial
        contacts.append(dict(bone=bone['file'],maxDepthMm=float(depth.max()),maxDepthIncreaseMm=float(increase.max()),
                             newInsideVertices=int((inside&(initial==0)).sum())))
    result=dict(angle=angle,contacts=contacts,sampledOnly=True)
    print('REMESH_VIS_CONTACT '+json.dumps(result,allow_nan=False),flush=True)
    (out/f'static-{int(angle)}.json').write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')
(r/'trajectory.json').write_text(json.dumps(visual,allow_nan=False))
(out/'sources.json').write_text(json.dumps(dict(candidateArchiveSha256=sha(file),frames=visual,
     motionCertified=False,releaseEligible=False),indent=2,allow_nan=False)+'\n')
