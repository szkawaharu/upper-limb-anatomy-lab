"""Absolute overlap and onset relative to the actual neutral skeleton, fixed poses only."""
import json, hashlib, runpy
from pathlib import Path
import numpy as np
import trimesh

root=Path('test-results')
exp=root/'deployed-preview/research/trap-preview/data'
read=lambda p: json.loads(p.read_text())
m=read(exp/'manifest.json')
assert m['side']=='right' and [m[k] for k in ('plane','neck','axial')]==[0,0,0]
def read_array(name,dtype,key):
    raw=(exp/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==m[key]
    return np.frombuffer(raw,dtype=dtype)
f=read_array('triangles.u32le','<u4','trianglesSha256').reshape((-1,3))
world=read_array('positions.f32le','<f4','positionsSha256').astype(float).reshape((-1,m['vertexCount'],3))*m['worldUnitsPerMm']+m['worldCenter']
poses=read(root/'native-rig.json')
assert [s['angle'] for s in poses]==[0,12,15,0] and poses[0]==poses[-1]
assert world.shape==(len(m['angles']),23187,3) and len(f)==46402
mod=runpy.run_path('experiment/scripts/experimental/audit-trap-edge-crossing-screen.py')
evaluate,posed_bone=mod['evaluate'],mod['posed_bone']

def depth(q,t,p):
    bone=trimesh.Trimesh(vertices=q,faces=t,process=False)
    assert bone.is_watertight and bone.is_winding_consistent and bone.volume>0
    z=np.zeros(len(p))
    ids=np.flatnonzero(((p>=bone.bounds[0]-1e-9)&(p<=bone.bounds[1]+1e-9)).all(1))
    for ix in np.array_split(ids,max(1,(len(ids)+63)//64)):
        if len(ix): z[ix]=np.maximum(trimesh.proximity.signed_distance(bone,p[ix]),0)
    assert np.isfinite(z).all()
    return z / m['worldUnitsPerMm']

rows=[]; baseline=None
for s in poses[:3]:
    a=s['angle']
    if a:
        prior=read(root/'chart-frames'/f'original-{a}.json')
        assert prior['anchors']=={'a':s['a'],'b':s['b']} and prior['scapula']==s['scapula']
    bones={key:posed_bone(Path('/tmp/edge-atlas')/file,s[pose],s['scale'])
           for key,file,pose in [('clavicle','FMA13322.stl','b'),('scapula','FMA13395.stl','scapula')]}
    p=world[m['angles'].index(a)]
    checks=evaluate({'pts':p,'faces':f},bones)
    t=p[f]
    # Stable vertex, centroid and midpoint IDs across poses, not an exhaustive bound.
    samples=np.concatenate((p,t.mean(1),(t[:,0]+t[:,1])*.5,(t[:,1]+t[:,2])*.5,(t[:,2]+t[:,0])*.5))
    depths={k:depth(q,t,samples) for k,(q,t) in bones.items()}
    if a==0: baseline=(checks,depths)
    item={'angle':a,'nonadjacentSelf':len(checks['self']),'degenerate':len(checks['degenerateFaceIds']),'notContinuous':True}
    for k in bones:
        near=depths[k]; old=baseline[1][k]
        delta=near-old; wi=int(np.argmax(delta))
        item[k]=dict(absoluteCrossingPairs=len(checks[k]),retainedNeutralPairs=len(checks[k]&baseline[0][k]),
                     newPairs=len(checks[k]-baseline[0][k]),removedPairs=len(baseline[0][k]-checks[k]),
                     maxDepthMm=float(near.max()),maxPerSampleDepthIncreaseMm=float(delta[wi]),worstIncreaseSample=wi,
                     insideSamples=int((near>1e-7).sum()),newInsideSamples=int(((near>1e-7)&(old<=1e-7)).sum()))
    rows.append(item)
    print('EDGE_NATIVE_ZERO '+json.dumps(item),flush=True)
(root/'native-relative-contact.json').write_text(json.dumps(rows,indent=2)+'\n')
