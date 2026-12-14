"""Build the contact-screened diagnostic display bundle, not a release."""
import hashlib,json,numpy as np
from pathlib import Path
from material_pose import material_to_world,rigid,boundary_targets
r=Path('test-results')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read=lambda p:json.loads(p.read_text())
rig=r/'wide-ninety'/'targets.json'
assert sha(rig)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
first=r/'first'/'midrange-audit'/'first-step-ring-trial.npz'
trial=r/'second'/'wide'/'midrange-audit'/'second-step-ring-trial.npz'
assert sha(first)=='c15f6671d8df98c5108e3bf07dae797ad1017be55779c18247973a2fe6cd40a0'
assert sha(trial)=='6f757736ea2903ee55e6d7d711d7a96d5f9d337014659a02d51b5ed2e6866d2e'
for name,artifact,sequence in [('first-contact',first,[45,46,47]),('second',trial,[46,47,48])]:
    report=read(r/name/'midrange-contact'/'wide-contact.json')
    assert report['rigSha256']==sha(rig) and report['candidateSha256']==sha(artifact)
    assert report['allSurfacePairsCleared'] and report['allAssignedBoneIntervalsPassed']
    assert not report['releaseEligible'] and not report['volumeCertified']
    x,y,z=sequence
    pairs=[(x,y),(y,z),(z,y),(y,x)]
    assert [tuple(g['angles']) for g in report['geometry']]==pairs
    assert all(g['distinct']==g['shared']==0 for g in report['geometry'])
    for bone in ('clavicle','scapula'):
        rows=[g for g in report['rows'] if g['bone']==bone]
        assert [tuple(g['angles']) for g in rows]==pairs
        assert all(g['passed'] and g['combinedMm']<=.100 and g['unresolved']==0 for g in rows)
with np.load(first,allow_pickle=False) as a,np.load(trial,allow_pickle=False) as b:
    assert list(a['angles'])==[45,46,47] and list(b['angles'])==[46,47,48]
    assert np.array_equal(a['faces'],b['faces']) and np.array_equal(a['nodes'][1],b['nodes'][0])
    assert a['nodes'].dtype==b['nodes'].dtype==np.dtype('float32') and a['nodes'].shape==b['nodes'].shape
    nodes=np.concatenate((a['nodes'][:1],b['nodes']));faces=b['faces']
angles=[45.,46.,47.,48.]
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as d:
    rest=d['nodes'];cls=d['classes'];scale=float(d['worldUnitsPerMm']);center=d['centerWorld'];n=len(d['sourcePoints'])
    assert np.array_equal(faces,d['sourceFaces'])
fixed=np.flatnonzero(cls>=0)
assert scale==.00555 and n==23187 and len(nodes)==4
poses={v['elev']:v for v in read(rig)['poses']}
p0=poses[45.]
assert all(poses[x]['a']==p0['a'] for x in angles)
for i,a in enumerate(angles):
    expect=boundary_targets(rest,fixed,cls,poses[a],center,scale)
    assert np.array_equal(nodes[i][fixed],expect.astype('f4'))
raw=np.ascontiguousarray(nodes[:,:n],dtype='<f4').tobytes()
indices=np.ascontiguousarray(faces,dtype='<u2').tobytes()
R,t=rigid(p0['a'])
bundle=dict(angles=angles,vertices=n,matrix=R.tolist(),offset=t.tolist(),center=center.tolist(),
            scale=scale,dataSha256=hashlib.sha256(raw).hexdigest(),indexSha256=hashlib.sha256(indices).hexdigest())
(r/'canonical-material.f32le').write_bytes(raw)
(r/'canonical-indices.u16le').write_bytes(indices)
(r/'canonical-material.json').write_text(json.dumps(bundle,separators=(',',':')))
checks=[]
a=nodes[:,:n].astype(float)
for x in np.arange(45.,48.01,.25).tolist():
    i=min(len(angles)-2,np.searchsorted(angles,x,side='right')-1)
    f=(x-angles[i])/(angles[i+1]-angles[i])
    pts=a[i]+f*(a[i+1]-a[i])
    world=material_to_world(pts,p0,center,scale)
    checks.append(dict(angle=x,points=world[[0,1,2659,2670,11345,23186,1063,223,10951,1284]].tolist()))
(r/'canonical-reference.json').write_text(json.dumps(checks))
out=r/'wide-visual-metadata';out.mkdir()
(out/'bundle-provenance.json').write_text(json.dumps(dict(firstSha256=sha(first),candidateSha256=sha(trial),fallbackControls=[44.75,48.25],fallbackJoinsCertified=False,joined46Exactly=True,releaseEligible=False,
   volumeCertified=False,referenceSamples=len(checks),screenedBothMovingBones=True),indent=2)+'\n')
