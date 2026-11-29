"""Full-surface depth-increase screen on one selected actual frame interval.
Uses saved equilibrium knots and the declared linear/SLERP trajectory.
"""
import json,os,hashlib,urllib.request
from pathlib import Path
import numpy as np
import trimesh
from scipy.spatial.transform import Rotation

src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
files=sorted(src.glob('accepted-*-index-*.npz'))
assert files
a=np.load(files[0]);faces=a['faces'];n=int(faces.max()+1);rest=a['rest'][:n]+a['center']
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
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)

from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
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


stored=os.environ.get('QA_STORED_PLAYBACK','0')=='1'
k=int(os.environ['QA_FRAME_INDEX'])
direction=int(os.environ.get('QA_DIRECTION','1'))
assert direction in (-1,1)
assert 0<=k<len(frames) and 0<=k+direction<len(frames)
if stored:
    assert 'QA_INTERPOLATION_SEED' not in os.environ
    old=a
else:
    old=np.load(os.environ['QA_INTERPOLATION_SEED'])
matches=[]
for f in files:
    new=np.load(f)
    for keyname in ['rest','tets','faces','fixed','classes','center']:
        assert np.array_equal(old[keyname],new[keyname]),keyname
    i,j=int(old['index']),int(new['index'])
    if stored:
        for d in (old,new):
            assert np.array_equal(d['nodes'],d['nodes'].astype(np.float32).astype(np.float64))
        if i==j:
            assert np.array_equal(old['nodes'],new['nodes']), 'duplicate frame differs'
            continue
        assert abs(i-j)==1, 'missing stored frame'
    assert direction*(j-i)>0, 'unexpected traversal direction'
    if direction*(k-i)>=0 and direction*(j-(k+direction))>=0:
        matches.append((old,new,i,j))
    old=new
assert len(matches)==1, 'frame interval must be covered exactly once'
old,new,i,j=matches[0]
fa,fb=frames[k],frames[k+direction]
s=fa['scale'];o=np.asarray(fa['sourceOrigin']);shift=np.array([0,1.70,.08])
assert s==fb['scale'] and np.array_equal(o,fb['sourceOrigin'])
ba,bb=fa['bones'][key],fb['bones'][key]
assert np.array_equal(ba['rest'],bb['rest'])
x,y=old['nodes'][:n]+old['center'],new['nodes'][:n]+new['center']
def world(t):
    return (((1-t)*x+t*y)-o)@Q.T*s+shift
def atlas(local):
    return (local+ba['rest']-shift)/s@Q+o
result=screen_triangle_depth(rest[faces],world((k-i)/(j-i))[faces],
    world((k+direction-i)/(j-i))[faces],ba['q'],bb['q'],ba['p'],bb['p'],
    s,atlas,signed_query,max_cells=int(os.environ.get('QA_MAX_CELLS','500000')))
report={'bone':key,'boneSHA256':expected,'fromIndex':k,'toIndex':k+direction,
        'fromDeg':k*.375,'toDeg':(k+direction)*.375,'storedFloat32Path':stored,**result,
        'actualBrowserPathCertified':False,'continuousTriangleContactCertified':False}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_TRIANGLE_DEPTH_REPORT '+json.dumps(report),flush=True)
