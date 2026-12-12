"""Prepare the verified native short trajectory, without editing the site."""
import hashlib,json
from pathlib import Path
import numpy as np
from material_pose import material_to_world
r=Path('test-results')
read=lambda p:json.loads(p.read_text())
poses=read(r/'volume/high-angle-rig.json')
rows=read(r/'volume/high-angle-volume-predictor.json')
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    center=cage['centerWorld']; scale=float(cage['worldUnitsPerMm'])
    faces=cage['sourceFaces']
assert scale==.00555 and len(faces)==46402
seed=r/'seed'
sr=read(seed/'report.json')
ss=sr['rows'][-1]
assert ss['passed'] is True and ss['elev']==15.75 and sr['boundedStageCompleted'] is True
assert ss['sha256']=='89604f5144e5d609a89fc07f43f3fb8691089059f027462fac0045f933bfe58c'
rv=read(r/'return/volume-16-return.json')
assert rv['midDeg']==15.875 and rv['midpointOutsideVolume']==0
assert [s['indices'] for s in rv['segments']]==[[6,5],[5,4]]
assert all(s['volume']['allElementsWithinGuard'] and s['distinct']['allNonadjacentPairsSeparatedByScreen'] and
           s['shared']['allSharedPairsSeparatedBeyondSharedFeature'] and
           len(s['bones'])==2 and all(b['allTriangleDepthIntervalsWithinGuard'] for b in s['bones'].values())
           for s in rv['segments'])
rec,=[x for x in rows if x['angle']==16 and x['mode']=='corrected-0.25']
root=r/'return'
def frame(path,folder,sha):
    assert path.parent==folder and hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with np.load(path,allow_pickle=False) as d:
        assert np.array_equal(faces,d['faces'])
        z=d['nodes'][:23187].astype('f4').astype(float)
        assert z.shape==(23187,3) and np.isfinite(z).all()
        return z
lo=frame(seed/ss['file'],seed,ss['sha256'])
mid=frame(root/'volume-15875-return.npz',root,rv['midpointSha256'])
hi=frame(r/'volume'/rec['file'],r/'volume',rec['sha256'])
grid=read(seed/'targets.json')['poses']
a,b,c=(next(x for x in grid if x['elev']==angle) for angle in (15.75,15.875,16))
assert a['a']==b['a']==c['a']==poses[1]['a']
f=faces.ravel().tolist()
poses_by_elev={x['elev']:x for x in grid}
def archive(deg,directory):
    folder=r/directory
    doc=read(folder/'report.json')
    [record]=[x for x in doc['rows'] if x['elev']==deg and x['passed'] is True]
    assert doc['lastAcceptedDeg']==deg and doc['boundedStageCompleted']
    return frame(folder/record['file'],folder,record['sha256'])
keys={15.25:archive(15.25,'quarter'),15.5:archive(15.5,'half'),15.75:lo,16:hi}
seq=[]
for i,(angle,z) in enumerate(keys.items()):
    pose=poses_by_elev[angle]
    d=dict(branch='nativeOut',index=i,angle=angle,id=f'bridge-{i}')
    xyz=material_to_world(z,pose,center,scale)
    d['sha256']=hashlib.sha256(np.ascontiguousarray(xyz,dtype='<f8').tobytes()).hexdigest()
    (r/f"trajectory-{d['id']}.json").write_text(json.dumps({**d,'pts':xyz.tolist(),'faces':f},separators=(',',':')))
    seq.append(d)
(r/'trajectory.json').write_text(json.dumps(seq))
