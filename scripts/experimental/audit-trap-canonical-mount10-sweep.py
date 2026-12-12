"""Independently recheck the archived 10.5–12 trajectory for the ordinary-render seam."""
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
assert sha(grid)=='6dd3ae1570761993d6a6d65fe06658c1b038a6057e8d1a99d22d205f51fc8e8d'
rigdir=grid.parent
report={'frameGridSha256':sha(grid)}
poses=read(grid)['poses']
assert [p['elev'] for p in poses]==[10+i/4 for i in range(9)]
assert all(p['a']==poses[0]['a'] for p in poses)
nodes=[]; hashes=[]
# Historical accepted-frame lines from the hash-pinned source run, rather
# than the incomplete report written after runner cancellation.
for idx,folder,digest in [
    (2,'intermediate','81a888e8d25134eb5c128eaf473ca54b3ed3cbd1b2ed2c27dde944355c423702'),
    (3,'intermediate','e3907dbe81b33665148789dab2789caea6e7fe38f4979eb7e5bd50eaf6c3e969'),
    (4,'intermediate','b1696fa1fe433971d8a317664db659a1351fb71746be476a7c56cf805871d2a2'),
    (5,'intermediate','5ebf1bae9c8abf2ca7dc248b72d2666d09215824bb3db33865a703894a113211'),
    (6,'intermediate','60bce34480c3756ac0c7e938649da07c4cae67c948001481b73e4d0041b4ec8b'),
    (7,'intermediate','6e137692efe079428bcf2c234751186b895fcd15eef4c8a82405b4f097bd21b3'),
    (8,'rig-bound','8b9d9b97cd655f02ecdd686be18c47dd341f3c952927b5f23f59616294be168a')]:
    files=[p for p in (items/folder).rglob('*.npz') if sha(p)==digest]
    assert len(files)==1,(folder,digest,[p.name for p in (items/folder).rglob('*.npz')])
    with np.load(files[0],allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces)
        x=z['nodes'].copy()
    expected=boundary_targets(rest,fixed,classes,poses[idx],center,scale)
    np.testing.assert_allclose(x[fixed],expected,rtol=0,atol=1e-9)
    nodes.append(x);hashes.append(digest)
out=items/'mount10-audit';out.mkdir(exist_ok=True)
meta=dict(sourceSha256=hashes,gridSha256=sha(grid),degrees=[10.5+i/4 for i in range(7)],
          productAccepted=False,segments=[])
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
for i in range(2,8):
    j=i+1
    a,b=poses[i],poses[j]
    x,y=nodes[i-2],nodes[j-2]
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    meta['segments'].append(row)
    print('CANONICAL_MOUNT10_SEGMENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        (out/'mount10-sweep.json').write_text(json.dumps(meta,indent=2)+'\n')
        print('CANONICAL_MOUNT10_BONE '+json.dumps(dict(indices=[i,j],bone=key,**result)),flush=True)

meta['allAssignedIntervalsPassed']=all(row['volume']['allElementsWithinGuard'] and
    row['distinct']['allNonadjacentPairsSeparatedByScreen'] and row['shared']['allSharedPairsSeparatedBeyondSharedFeature']
    and len(row['bones'])==2 and all(b['allTriangleDepthIntervalsWithinGuard'] and
        b['combinedCertifiedUpperMm']<=.100 for b in row['bones'].values()) for row in meta['segments'])
if meta['allAssignedIntervalsPassed']:
    f=out/'10_5-to-12-certified.npz'
    np.savez_compressed(f,angles=meta['degrees'],nodes=np.stack(nodes),faces=faces)
    meta['bundleSha256']=sha(f)
(out/'mount10-sweep.json').write_text(json.dumps(meta,indent=2)+'\n')
print('CANONICAL_MOUNT10_SUMMARY '+json.dumps({k:v for k,v in meta.items() if k!='segments'}),flush=True)
