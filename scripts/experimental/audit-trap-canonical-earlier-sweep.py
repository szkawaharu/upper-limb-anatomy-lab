"""Independently recheck the archived 13–14.5 trajectory for the ordinary-render seam."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from continuous_bone_triangle_depth import screen_triangle_depth,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from linear_volume_band import certify
import trimesh
from volumetric_preconditioner import coupled_boundary_predictor
from bounded_tet_volume import make_volume_corrector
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

grid=items/'rig-bound/targets.json'
assert sha(grid)=='6f6cd302a2c68c099f3bb7faa1f7411c83b5dbc4d76ec3819214e36048079e74'
rigdir=grid.parent
report={'frameGridSha256':sha(grid)}
poses=read(grid)['poses']
assert [p['elev'] for p in poses]==[13+i/4 for i in range(9)]
assert all(p['a']==poses[0]['a'] for p in poses[:7])
nodes=[]; hashes=[]
# Historical accepted-frame lines from the hash-pinned source run, rather
# than the incomplete report written after runner cancellation.
for idx,folder,digest in [
    (0,'thirteen','47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22'),
    (2,'fourteen-half','2cdc52a8cf90f75371d770a3daa37fe0d814b1b8518dec338e0600dcecde329d'),
    (4,'fourteen-half','d30642eaba91252b5d77fac323cd731360d16e6a3107fa472dbf3d7d64d9548f'),
    (6,'fourteen-half','b989321ff8e1f988b34e0f605430014de21542007935b85ece501e1e3dbbd1c5')]:
    files=[p for p in (items/folder).rglob('*.npz') if sha(p)==digest]
    assert len(files)==1,(folder,digest,[p.name for p in (items/folder).rglob('*.npz')])
    with np.load(files[0],allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces)
        x=z['nodes'].copy()
    expected=boundary_targets(rest,fixed,classes,poses[idx],center,scale)
    np.testing.assert_allclose(x[fixed],expected,rtol=0,atol=1e-9)
    nodes.append(x);hashes.append(digest)
out=items/'earlier-audit';out.mkdir(exist_ok=True)
meta=dict(sourceSha256=hashes,gridSha256=sha(grid),degrees=[13.,13.5,14.,14.5],
          productAccepted=False,segments=[])
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
for i,j in [(0,2),(2,4),(4,6)]:
    a,b=poses[i],poses[j]
    x,y=nodes[i//2],nodes[j//2]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    meta['segments'].append(row)
    print('CANONICAL_EARLIER_SEGMENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        assert bound['bone']==label and bound['gridSha256']==report['frameGridSha256']
        assert bound['quaternionAndFieldFloatingPointExact'] is False
        assert bound['poses'][str(i)]==a[key] and bound['poses'][str(j)]==b[key]
        r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(i,j)]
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
        (out/'earlier-sweep.json').write_text(json.dumps(meta,indent=2)+'\n')
        print('CANONICAL_EARLIER_BONE '+json.dumps(dict(indices=[i,j],bone=key,**result)),flush=True)

meta['allAssignedIntervalsPassed']=all(row['volume']['allElementsWithinGuard'] and
    row['distinct']['allNonadjacentPairsSeparatedByScreen'] and row['shared']['allSharedPairsSeparatedBeyondSharedFeature']
    and len(row['bones'])==2 and all(b['allTriangleDepthIntervalsWithinGuard'] and
        b['combinedCertifiedUpperMm']<=.100 for b in row['bones'].values()) for row in meta['segments'])
if meta['allAssignedIntervalsPassed']:
    f=out/'13-to-14_5-certified.npz'
    np.savez_compressed(f,angles=meta['degrees'],nodes=np.stack(nodes),faces=faces)
    meta['bundleSha256']=sha(f)
(out/'earlier-sweep.json').write_text(json.dumps(meta,indent=2)+'\n')
print('CANONICAL_EARLIER_SUMMARY '+json.dumps({k:v for k,v in meta.items() if k!='segments'}),flush=True)
