"""Audit native 30–41 degree bridge intervals against both bones and local geometry."""
import hashlib,json
from types import SimpleNamespace
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
from coupled_tet_frontier import repair_coupled_volume
import trimesh
from material_pose import boundary_targets,material_to_world

items=Path('test-results')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
fixture=items/'pilot/reference'
c=np.load(fixture/'cage.npz',allow_pickle=False)
s=np.load(fixture/'conforming.npz',allow_pickle=False)
rest=c['nodes']; faces=c['sourceFaces']; classes=c['classes']; fixed=np.flatnonzero(classes>=0)
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
scale=float(c['worldUnitsPerMm']); center=c['centerWorld']; n=len(c['sourcePoints'])
assert scale==.00555 and n==23187 and len(faces)==46402 and np.array_equal(rest[:n],s['points'])


rigdir=items/'wide-rig'
grid_sha='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
grid=rigdir/'targets.json'
assert sha(grid)==grid_sha


all_poses=read(grid)['poses']
poses=all_poses[30:33]
assert [q['elev'] for q in poses]==[45,45.5,46]
assert all(p['a']==poses[0]['a'] for p in poses)
src=items/'previous/45-60-strain-aware.npz'
base=read(items/'previous/wide-study.json')
rec,=[r for r in base['variants'] if r['mode']=='strain-aware']
assert base['gridSha256']==grid_sha and rec['lastDegree']==45.5
assert sha(src)==rec['sha256']=='68d7da54310c667cca9b5b29f92af685c9f28bdaa7ae28fad8c7f9b4efd3e241'
assert base['startSha256']=='7b32ffb377748030e434f535647bebdc64543ea0849e8fbd39f568fe77d2a940'
with np.load(src,allow_pickle=False) as z:
    assert np.array_equal(z['angles'],[45,45.5]) and np.array_equal(z['faces'],faces)
    root,raw0=z['nodes'].copy()
pin=lambda a:boundary_targets(rest,fixed,classes,a,center,scale)
assert np.linalg.norm(root[fixed]-pin(poses[0]),axis=1).max()<1e-8
assert np.linalg.norm(raw0[fixed]-pin(poses[1]),axis=1).max()<1e-8
target=pin(poses[2])
predict=solid.predict_boundary(raw0+.96*(raw0-root),target)
raw1,info=repair_coupled_volume(solid,predict)
assert info['used'] and np.array_equal(raw1[fixed],target)
patch=np.unique(faces[[41313,41314,41323,41329]])
assert patch.tolist()==[2659,2660,2662,2663,2667,2670] and (classes[patch]<0).all()
# Preserve just this local shape, while the patch centre follows current motion.
lock=np.union1d(solid.fixed,patch)
local=SimpleNamespace(rest=solid.rest,tets=solid.tets,fixed=lock,free=np.setdiff1d(solid.free,lock),
                      inverse=solid.inverse,edges=solid.edges)
nodes=[root]
for k,raw in enumerate([raw0,raw1],1):
    z=raw.copy()
    z[patch]=raw[patch].mean(0)+(root[patch]-root[patch].mean(0))
    z,fit=repair_coupled_volume(local,z,trust=.025,limit=30)
    mm=float(np.linalg.norm(z-raw,axis=1).max())
    assert mm<.025 and np.array_equal(z[fixed],raw[fixed])
    nodes.append(z)
    print('EDGE_PATCH46_SHAPE '+json.dumps(dict(angle=poses[k]['elev'],movementMm=mm,adjustment=fit)),flush=True)
nodes=np.asarray(nodes)
out=items/'patch46'; out.mkdir()
packed=out/'45-46-outbound-patched.npz'
np.savez_compressed(packed,nodes=nodes,faces=faces,angles=[q['elev'] for q in poses])
first,last=0,2
def tangent(x):
    y=x[faces]
    return (y[:,1:]-y[:,:1]).transpose(0,2,1)
D=tangent(rest)
normalizer=np.linalg.inv(np.linalg.cholesky(D.transpose(0,2,1)@D).transpose(0,2,1))
def surface_diagnostic(x):
    A=tangent(x)@normalizer
    s=np.linalg.svd(A,compute_uv=False)
    return dict(min=float(s[:,1].min()),max=float(s[:,0].max()),
                p01=float(np.quantile(s[:,1],.01)),p99=float(np.quantile(s[:,0],.99)),
                outside025To4=int(((s[:,1]<.25)|(s[:,0]>4)).sum()))
rows=[]
path=out/'swept-46-patch.json'
meta=dict(rows=rows,frameGridSha256=grid_sha,shapesSha256=sha(packed),
          productAccepted=False,equilibriumCertified=False,direction='outbound')
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()

for i in range(first,last):
    j=i+1
    a,b,x,y=poses[i],poses[j],nodes[i],nodes[j]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    row.update(angles=[a['elev'],b['elev']],surfaceDiagnostic=[surface_diagnostic(x),surface_diagnostic((x+y)*.5),surface_diagnostic(y)])
    print('EDGE_SURFACE_DIAGNOSTIC '+json.dumps(dict(angles=row['angles'],samples=row['surfaceDiagnostic'])),flush=True)
    rows.append(row)
    print('EDGE_PATCH46_SWEEP '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
        volumeUnresolved=J['unresolvedCount'],distinct=distinct['allNonadjacentPairsSeparatedByScreen'],
        distinctUnresolved=distinct['unresolvedCount'],shared=shared['allSharedPairsSeparatedBeyondSharedFeature'],
        sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']))),flush=True)
    for key,file,digest in [('b','FMA13322.stl','f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be'),
                            ('scapula','FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')]:
        bonepath=Path('/tmp/upper-limb-atlas')/file
        assert sha(bonepath)==digest
        bone=trimesh.load_mesh(bonepath,process=True)
        assert bone.is_watertight and bone.is_winding_consistent
        bone.vertices=np.asarray(bone.vertices)@Q.T+offset-center/scale
        def signed(q):
            lo,hi=bone.bounds
            box=np.linalg.norm(np.maximum(np.maximum(lo-q,q-hi),0),axis=1)
            value=-box
            inside=np.flatnonzero(box==0)
            for start in range(0,len(inside),128):
                ii=inside[start:start+128]
                _,d,_=trimesh.proximity.closest_point(bone,q[ii])
                value[ii]=np.where(bone.contains(q[ii]),d,-d)
            return value
        label='clavicle' if key=='b' else 'scapula'
        boundpath=rigdir/f'rig-bound-{label}.json'
        bound=read(boundpath)
        assert bound['bone']==label and bound['gridSha256']==grid_sha
        assert bound['quaternionAndFieldFloatingPointExact'] is False
        assert bound['poses'][str(i+30)]==a[key] and bound['poses'][str(j+30)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(i+30,j+30)]
        e=float(r0['pointBoundMm'])
        assert 0<=r0['sampleMaxMm']<=e<.05
        reserve=float(np.ceil(e*1000)/1000)
        b0,b1=a[key],b[key]
        assert b0['rest']==b1['rest']
        to_mm=lambda local:(local+np.asarray(b0['rest'])-center)/scale
        result=screen_triangle_depth(rest[faces],material_to_world(x[:n],a,center,scale)[faces],
            material_to_world(y[:n],b,center,scale)[faces],b0['q'],b1['q'],b0['p'],b1['p'],scale,to_mm,
            signed,tolerance=.100-reserve,max_cells=2000000,relative_bound=True)
        result.update(rigReserveMm=reserve,rigBoundSha256=sha(boundpath),combinedCertifiedUpperMm=(result['maxCertifiedUpperIncreaseMm']+reserve if result['allTriangleDepthIntervalsWithinGuard'] else None))
        row['bones'][key]=result
        print('EDGE_PATCH46_SWEEP_BONE '+json.dumps(dict(indices=[i,j],bone=key,
                   depthPass=result['allTriangleDepthIntervalsWithinGuard'],
                   sampled=result['maxObservedIncreaseMm'],unresolved=result['unresolvedCells'],
                   combined=result['combinedCertifiedUpperMm'])),flush=True)
        path.write_text(json.dumps(meta,indent=2)+'\n')
    row['passed']=bool(J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and
        shared['allSharedPairsSeparatedBeyondSharedFeature'] and
        all(d['allTriangleDepthIntervalsWithinGuard'] and d['combinedCertifiedUpperMm']<=.100 for d in row['bones'].values()))
    path.write_text(json.dumps(meta,indent=2)+'\n')
meta['allAssignedIntervalsPassed']=len(rows)==last-first and all(r['passed'] for r in rows)
path.write_text(json.dumps(meta,indent=2)+'\n')
print('EDGE_PATCH46_SWEEP_SUMMARY '+json.dumps(dict(
    angles=[poses[first]['elev'],poses[last]['elev']],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)
