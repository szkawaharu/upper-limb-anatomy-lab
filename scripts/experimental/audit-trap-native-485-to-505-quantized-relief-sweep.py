"""Audit relief through the 49-degree rounding correction against both bones and local geometry."""
import hashlib,json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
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


half=items/'wide-rig'
quarter=items/'quarter-rig'
half_sha='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
quarter_sha='be5c21145a878cd3978327de6cb6fffaba002546eb7af6ed026849c65346b871'
source_grid='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
h=half/'targets.json';q=quarter/'targets.json'
assert sha(h)==half_sha and sha(q)==quarter_sha
hp=read(h)['poses'];qp=read(q)['poses']
assert all(hp[38][k]==qp[16][k] for k in ('a','b','scapula','elev'))
poses=[hp[37]]+qp[16:23]
assert [p['elev'] for p in poses]==[48.5,49,49.25,49.5,49.75,50,50.25,50.5]
assert all(p['a']==poses[0]['a'] for p in poses)
base=read(items/'previous/wide-study.json')
assert base['file']=='45-51-quantized-relief-path.npz' and base['gridSha256']==source_grid and base['lastDegree']==50.5
assert [r['angle'] for r in base['rows']]==[49,49.25,49.5,49.75,50,50.25,50.5,50.75]
assert all(r['accepted'] for r in base['rows'][:-1]) and not base['rows'][-1]['accepted']
packed=items/'previous'/base['file']
earlier=read(items/'source-485/wide-study.json')
prior_path=items/'source-485'/earlier['file']
assert prior_path.name=='45-50-shoulder-relief-path.npz' and earlier['lastDegree']==48.5
assert sha(prior_path)==earlier['sha256'] and earlier['inheritedShapeSha256']==base['inheritedShapeSha256']
prior_cert=read(items/'checked/swept-45-to-485-early-relief.json')
assert prior_cert['allAssignedIntervalsPassed'] and prior_cert['shapesSha256']==sha(prior_path)
assert prior_cert['frameGridSha256']==half_sha
assert sha(packed)==base['sha256']
with np.load(packed,allow_pickle=False) as z, np.load(prior_path,allow_pickle=False) as prior:
    assert np.array_equal(z['angles'][7:],[p['elev'] for p in poses])
    assert np.array_equal(z['faces'],faces) and np.array_equal(prior['faces'],faces)
    assert z['nodes'][:8].tobytes()==prior['nodes'].tobytes()
    nodes=z['nodes'][7:].copy()
for k,p in enumerate(poses):
    assert np.linalg.norm(nodes[k][fixed]-boundary_targets(rest,fixed,classes,p,center,scale),axis=1).max()<1e-8
out=items/'wide-audit'; out.mkdir()
first,last=0,7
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
path=out/'swept-485-to-505-quantized-relief.json'
meta=dict(rows=rows,frameGridSha256=[half_sha,quarter_sha],shapesSha256=sha(packed),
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
    print('EDGE_485_505_QUANTIZED_RELIEF_SWEEP '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        rigdir,grid_sha,ii,jj=(half,half_sha,37,38) if i==0 else (quarter,quarter_sha,i+15,j+15)
        boundpath=rigdir/f'rig-bound-{label}.json'
        bound=read(boundpath)
        assert bound['bone']==label and bound['gridSha256']==grid_sha
        assert bound['quaternionAndFieldFloatingPointExact'] is False
        assert bound['poses'][str(ii)]==a[key] and bound['poses'][str(jj)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(ii,jj)]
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
        print('EDGE_485_505_QUANTIZED_RELIEF_SWEEP_BONE '+json.dumps(dict(indices=[i,j],bone=key,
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
print('EDGE_485_505_QUANTIZED_RELIEF_SWEEP_SUMMARY '+json.dumps(dict(
    angles=[poses[first]['elev'],poses[last]['elev']],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)

