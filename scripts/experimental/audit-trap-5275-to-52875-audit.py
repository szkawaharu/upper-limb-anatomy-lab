"""Independently audit the exact 52.75 to 52.875 rounded motion segment."""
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


rigdir=items/'wide-rig'
grid_sha='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
g=rigdir/'targets.json'
assert sha(g)==grid_sha
idx=[62,63]
poses=[read(g)['poses'][i] for i in idx]
assert [p['elev'] for p in poses]==[52.75,52.875]
anchor=items/'certified-anchor/45-535-ring-relief-path.npz'
anchor_digest='cf244630434876cf4d3190cc0416d677d3c2fc2928f01b8f3294424259c6885d'
assert sha(anchor)==anchor_digest
prev=read(items/'prior-proof/swept-5075-to-5275-ring-relief.json')
assert prev['allAssignedIntervalsPassed'] and prev['shapesSha256']==anchor_digest
assert prev['rows'][-1]['angles']==[52.5,52.75]
incoming=items/'candidate'
p=incoming/'52.875-continue-unverified.npz'
digest='6d1e61b4a192ea7cc6063a49a89a176657c117beae41eb7d66113772317d550b'
report=read(incoming/'trial.json')
assert len(report)==1 and report[0]['endpointSha256']==sha(p)==digest
assert report[0]['sweptVolumeUnresolved']==report[0]['after']['outside']==0
with np.load(anchor,allow_pickle=False) as a,np.load(p,allow_pickle=False) as b:
    assert a['angles'][-1]==52.75 and b['angles'].tolist()==[52.875]
    assert np.array_equal(a['faces'],faces) and np.array_equal(b['faces'],faces)
    assert a['nodes'][-1].shape==b['nodes'].shape==rest.shape
    nodes=[a['nodes'][-1].copy(),b['nodes'].copy()]
for i,p in enumerate(poses):
    # The archived start retains exact Float64 pin coordinates; the candidate
    # is stored as the nearest Float32 and is audited as actually displayed.
    raw=boundary_targets(rest,fixed,classes,p,center,scale)
    if i==0:
        assert np.linalg.norm(nodes[i][fixed]-raw,axis=1).max()<1e-8
    else:
        assert np.array_equal(nodes[i][fixed],raw.astype('f4'))
out=items/'independent-audit'; out.mkdir()
first,last=0,1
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
path=out/'swept-5275-to-52875.json'
meta=dict(rows=rows,frameGridSha256=grid_sha,startShapeArchiveSha256=anchor_digest,endpointArchiveSha256=digest,
          productAccepted=False,equilibriumCertified=False,direction='same-path forward and reverse')
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()

for i,j in [(0,1),(1,0)]:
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
    print('EDGE_5275_52875_INDEPENDENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        ii,jj=idx[i],idx[j]
        boundpath=rigdir/f'rig-bound-{label}.json'
        bound=read(boundpath)
        assert bound['bone']==label and bound['gridSha256']==grid_sha
        assert bound['quaternionAndFieldFloatingPointExact'] is False
        assert bound['poses'][str(ii)]==a[key] and bound['poses'][str(jj)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==tuple(sorted((ii,jj)))]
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
        print('EDGE_5275_52875_INDEPENDENT_BONE '+json.dumps(dict(indices=[i,j],bone=key,
                   depthPass=result['allTriangleDepthIntervalsWithinGuard'],
                   sampled=result['maxObservedIncreaseMm'],unresolved=result['unresolvedCells'],
                   combined=result['combinedCertifiedUpperMm'])),flush=True)
        path.write_text(json.dumps(meta,indent=2)+'\n')
    row['passed']=bool(J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and
        shared['allSharedPairsSeparatedBeyondSharedFeature'] and
        all(d['allTriangleDepthIntervalsWithinGuard'] and d['combinedCertifiedUpperMm']<=.100 for d in row['bones'].values()))
    path.write_text(json.dumps(meta,indent=2)+'\n')
meta['allAssignedIntervalsPassed']=len(rows)==2 and all(r['passed'] for r in rows)
path.write_text(json.dumps(meta,indent=2)+'\n')
print('EDGE_5275_52875_INDEPENDENT_SUMMARY '+json.dumps(dict(
    angles=[poses[first]['elev'],poses[last]['elev']],passed=meta['allAssignedIntervalsPassed'])),flush=True)
if not meta['allAssignedIntervalsPassed']:
    raise SystemExit(2)

