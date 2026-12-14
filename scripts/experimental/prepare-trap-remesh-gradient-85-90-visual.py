"""Build the contact-screened diagnostic display bundle, not a release."""
import hashlib,json,numpy as np
from pathlib import Path
from material_pose import material_to_world,rigid,boundary_targets
r=Path('test-results')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read=lambda p:json.loads(p.read_text())
src=r/'path'/'diagnostic-passage.npz'
rig=r/'wide-ninety'/'targets.json'
c=read(r/'contact'/'wide-contact.json')
assert c['allAssignedBoneIntervalsPassed'] and not c['releaseEligible'] and not c['volumeCertified']
assert c['sourceSha256']==sha(src) and c['rigSha256']==sha(rig)
assert len(c['rows'])==40 and all(row['passed'] for row in c['rows'])
with np.load(src,allow_pickle=False) as d:
    nodes=d['nodes'];angles=d['angles'].tolist();faces=d['faces']
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as d:
    rest=d['nodes'];cls=d['classes'];scale=float(d['worldUnitsPerMm']);center=d['centerWorld'];n=len(d['sourcePoints'])
    assert np.array_equal(faces,d['sourceFaces'])
fixed=np.flatnonzero(cls>=0)
assert scale==.00555 and n==23187 and angles==np.arange(85.,90.01,.5).tolist()
poses={v['elev']:v for v in read(rig)['poses']}
p0=poses[85.]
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
for x in [85,85.5,86.25,87,87.5,88,88.25,89,89.75,90]:
    i=min(len(angles)-2,np.searchsorted(angles,x,side='right')-1)
    f=(x-angles[i])/(angles[i+1]-angles[i])
    pts=a[i]+f*(a[i+1]-a[i])
    world=material_to_world(pts,p0,center,scale)
    checks.append(dict(angle=x,points=world[[0,1,2659,2670,11345,23186]].tolist()))
(r/'canonical-reference.json').write_text(json.dumps(checks))
out=r/'wide-visual-metadata';out.mkdir()
(out/'bundle-provenance.json').write_text(json.dumps(dict(sourceSha256=sha(src),releaseEligible=False,
   volumeCertified=False,referenceSamples=len(checks),screenedBothMovingBones=True),indent=2)+'\n')
