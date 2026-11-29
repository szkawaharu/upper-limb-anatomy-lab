"""Audit pointwise penetration-depth bounds during declared linear/SLERP playback.
Not a continuous triangle-mesh collision certificate or product acceptance.
"""
import json,os,hashlib,urllib.request
from pathlib import Path
import numpy as np
import trimesh
from scipy.spatial.transform import Rotation
from actual_bone_contact import mesh_distances

src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
files=sorted(src.glob('accepted-*-index-*.npz'))
assert files
a=np.load(files[0]);faces=a['faces'];n=int(faces.max()+1);rest=a['rest'][:n]+a['center'];classes=a['classes'][:n]
edges=np.unique(np.sort(np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]),axis=1),axis=0)
def samples(v):
    return np.concatenate([v,v[edges].mean(axis=1),v[faces].mean(axis=1)])
fixed=np.concatenate([classes>=0,np.all(classes[edges]>=0,axis=1),np.all(classes[faces]>=0,axis=1)])
p=samples(rest)
frames=json.loads((src/'levator-solid-frames.json').read_text())['frames']
evidence=json.loads(Path('docs/validation/v076/levator-attachment-surfaces.json').read_text())
cache=Path(os.environ.get('ATLAS_CACHE','/tmp/upper-limb-atlas'));cache.mkdir(parents=True,exist_ok=True)
url='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'
keys={'C1':'FMA12519.stl','C2':'FMA12520.stl','C3':'FMA12521.stl','C4':'FMA12522.stl','scapula':'FMA13395.stl'}
key=os.environ['QA_BONE'];file=keys[key];path=cache/file
expected=next(x['sha256'] for x in evidence['sources'] if x['file']==file)
if not path.exists():
    with urllib.request.urlopen(url+file,timeout=90) as f:path.write_bytes(f.read())
assert hashlib.sha256(path.read_bytes()).hexdigest()==expected
bone=trimesh.load_mesh(path,process=True)
assert bone.is_watertight,'Bone source not closed'
# Embree accelerates occupancy; nearest-point depth still uses actual triangles.
def query(v):
    ds=[];ins=[]
    for i in range(0,len(v),2048):
        d,_,inside=mesh_distances(bone,v[i:i+2048]);ds.append(d);ins.append(inside)
    return np.concatenate(ds),np.concatenate(ins)
baseline,baseinside=query(p)
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)

from continuous_bone_point_depth import screen_depth,synthetic
synthetic()
def signed_query(v):
    # Outside the bone AABB, distance to the box is a lower bound on
    # distance to the bone, hence its negative is a conservative upper bound.
    lo,hi=bone.bounds
    offset=np.maximum(np.maximum(lo-v,v-hi),0)
    boxdist=np.linalg.norm(offset,axis=1)
    signed=-boxdist
    ids=np.flatnonzero(boxdist==0)
    for i in range(0,len(ids),128):
        use=ids[i:i+128]
        _,dist,_=trimesh.proximity.closest_point(bone,v[use])
        inside=bone.contains(v[use])
        signed[use]=np.where(inside,dist,-dist)
    return signed

# The screen accepts a conservative upper bound for signed distance; a
# negative AABB upper bound cannot produce a false measured violation.
stored=os.environ.get('QA_STORED_PLAYBACK','0')=='1'
if stored:
    assert 'QA_INTERPOLATION_SEED' not in os.environ
    old=a
else:
    old=np.load(os.environ['QA_INTERPOLATION_SEED'])
rows=[]
for f in files:
    new=np.load(f)
    for k in ['rest','tets','faces','fixed','classes','center']:
        assert np.array_equal(old[k],new[k]),k
    i,j=int(old['index']),int(new['index'])
    if stored:
        assert np.array_equal(new['nodes'],new['nodes'].astype(np.float32).astype(np.float64))
        assert np.array_equal(old['nodes'],old['nodes'].astype(np.float32).astype(np.float64))
        if i==j:
            assert np.array_equal(old['nodes'],new['nodes']), 'duplicate stored frame differs'
            continue
        assert abs(j-i)==1, 'missing stored frame'
    else:
        assert i!=j
    step=1 if j>i else -1
    x,y=samples(old['nodes'][:n]+old['center']),samples(new['nodes'][:n]+new['center'])
    for k in range(i,j,step):
        fa,fb=frames[k],frames[k+step]
        s=fa['scale'];o=np.asarray(fa['sourceOrigin']);shift=np.array([0,1.70,.08])
        assert s==fb['scale'] and np.array_equal(o,fb['sourceOrigin'])
        ba,bb=fa['bones'][key],fb['bones'][key]
        assert np.array_equal(ba['rest'],bb['rest'])
        def world(t):
            return (((1-t)*x+t*y)-o)@Q.T*s+shift
        def atlas(local):
            return (local+ba['rest']-shift)/s@Q+o
        result=screen_depth(world((k-i)/(j-i)),world((k+step-i)/(j-i)),
            ba['q'],bb['q'],ba['p'],bb['p'],s,atlas,signed_query,baseline)
        row={'fromIndex':k,'toIndex':k+step,'fromDeg':k*.375,'toDeg':(k+step)*.375,**result}
        rows.append(row)
        print('LEVATOR_CONTINUOUS_BONE_CASE '+json.dumps(row),flush=True)
    old=new
assert rows
report={'storedFloat32Path':stored,'bone':key,'boneSHA256':expected,'rows':rows,
        'guardMm':.1,'allPointDepthIntervalsWithinGuard':all(x['allPointDepthIntervalsWithinGuard'] for x in rows),
        'pointFrameIntervals':sum(x['samples'] for x in rows),
        'unresolvedSubintervals':sum(x['unresolvedSubintervals'] for x in rows),
        'violationSubintervals':sum(x['violationSubintervals'] for x in rows),
        'maxObservedIncreaseMm':max(x['maxObservedIncreaseMm'] for x in rows),
        'maxCertifiedUpperIncreaseMm':max(x['maxCertifiedUpperIncreaseMm'] for x in rows),
        'actualBrowserPathCertified':False,'continuousTriangleContactCertified':False,
        'strictNoNewInsideCertified':False,'exactArithmeticCertified':False,'productAccepted':False}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_CONTINUOUS_BONE_REPORT '+json.dumps({k:v for k,v in report.items() if k!='rows'}),flush=True)
