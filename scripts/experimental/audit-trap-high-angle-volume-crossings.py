"""Verify corrections against actual bones and neutral at fixed native poses."""
import hashlib,json,runpy
from pathlib import Path
import numpy as np
from material_pose import material_to_world

root=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
args=read(root/'volume/high-angle-volume-predictor.json')
poses=read(root/'volume/high-angle-rig.json')
assert [p['angle'] for p in poses]==[0,16,30,45,60,90,0] and poses[0]==poses[-1]
assert [(r['angle'],r['mode']) for r in args]==[(a,m) for a in (16,30,90) for m in ('seed','corrected-0.25','corrected-1.0')]
mod=runpy.run_path('experiment/scripts/experimental/audit-trap-edge-crossing-screen.py')
evaluate,posed_bone=mod['evaluate'],mod['posed_bone']
with np.load(root/'pilot/reference/cage.npz',allow_pickle=False) as c:
    f=c['sourceFaces']; rest=c['sourcePoints']; center=c['centerWorld']; scale=float(c['worldUnitsPerMm'])
assert len(rest)==23187 and len(f)==46402 and scale==.00555
def check(p,pose):
    assert np.isfinite(p).all() and p.shape==rest.shape
    bones={name:posed_bone(Path('/tmp/upper-limb-atlas')/file,pose[k],scale)
           for name,file,k in [('clavicle','FMA13322.stl','b'),('scapula','FMA13395.stl','scapula')]}
    return evaluate({'pts':material_to_world(p,pose,center,scale),'faces':f},bones)

neutral=check(rest,poses[0])
seed={}
result=[]
for r in args:
    a,m=r['angle'],r['mode']
    if m not in ('seed','corrected-0.25' if a==16 else 'corrected-1.0'):
        continue
    file=root/'volume'/r['file']
    assert file.parent==root/'volume' and sha(file)==r['sha256']
    with np.load(file,allow_pickle=False) as data:
        assert np.array_equal(f,data['faces'])
        pts=data['surface'].copy()
    cur=check(pts,next(pose for pose in poses if pose['angle']==a))
    if m=='seed': seed[a]=cur
    row=dict(angle=a,mode=m,degenerate=len(cur['degenerateFaceIds']),continuousCertified=False)
    for k in ('self','clavicle','scapula'):
        row[k]={'total':len(cur[k]),'newVsNeutral':len(cur[k]-neutral[k]),
                'newVsSeed':len(cur[k]-seed[a][k]),'removedVsSeed':len(seed[a][k]-cur[k])}
    print('EDGE_BOUNDED_CROSSINGS '+json.dumps(row),flush=True)
    result.append(row)
(root/'volume-crossings.json').write_text(json.dumps(result,indent=2)+'\n')
