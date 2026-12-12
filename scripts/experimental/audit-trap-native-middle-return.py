"""Probe an independent midpoint on the 16–15.75 degree native return."""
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
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
rigdir=items/'rig-bound'
grid=rigdir/'targets.json'
report={'frameGridSha256':sha(grid)}
assert report['frameGridSha256']=='4133ee34982fb9c342d785675524b7fbb9e20c0300d3b165fa5e418746a79483'
ps=read(grid)['poses']
assert [p['elev'] for p in ps]==[15.25,15.375,15.5,15.625,15.75,15.875,16]
nodes={}
for idx,source in [(0,'quarter'),(2,'half'),(4,'seed')]:
    folder=items/source
    r=read(folder/'report.json')
    assert r['lastAcceptedDeg']==ps[idx]['elev'] and r.get('boundedStageCompleted')
    [e]=[q for q in r['rows'] if q['elev']==ps[idx]['elev'] and q['passed'] is True]
    f=folder/e['file']
    assert f.parent==folder and sha(f)==e['sha256']
    with np.load(f,allow_pickle=False) as record:
        assert np.array_equal(record['faces'],faces)
        X=record['nodes'].copy()
        assert len(X)==len(rest)
        np.testing.assert_allclose(X[fixed],pins(ps[idx]),rtol=0,atol=1e-9)
        nodes[idx]=X
evalj,correct=make_volume_corrector(solid)
for idx,tag in [(4,'15625'),(2,'15375')]:
    base,mid,finish=ps[idx-2:idx+1]
    assert base['a']==mid['a']==finish['a']
    X,Y=nodes[idx-2],nodes[idx]
    target=pins(mid)
    Z0,lin=coupled_boundary_predictor(solid,Y,target,1000.)
    assert np.array_equal(Z0[fixed],target) and evalj(Z0).min()>1e-9
    Z,steps=correct(Z0,.15)
    assert np.array_equal(Z[fixed],target) and evalj(Z).min()>1e-9
    d=Z-(X+Y)*.5
    jj=evalj(Z)
    sv=np.linalg.svd(solid.edges(Z)@solid.inverse,compute_uv=False)
    mid_file=items/f'volume-{tag}-return.npz'
    np.savez_compressed(mid_file,nodes=Z,faces=faces)
    rel=np.linalg.norm(d[:n],axis=1)
    meta=dict(midpointSha256=sha(mid_file),fromDeg=finish['elev'],toDeg=base['elev'],midDeg=mid['elev'],
              midpointOutsideVolume=int(((jj<.95)|(jj>1.05)).sum()),midpointMinJ=float(jj.min()),
              midpointMaxJ=float(jj.max()),midpointMinStretch=float(sv.min()),midpointMaxStretch=float(sv.max()),
              divergentFromSimpleReverseP95Mm=float(np.quantile(rel,.95)),divergentMaxMm=float(rel.max()),
              derivativeJumpMaxMmPerDegree=float(16*rel.max()),linearBackwardError=lin['linearBackwardError'],
              attachmentPositionsMatched=True,volumeCorrectionSteps=len(steps),productAccepted=False,segments=[])
    print('MIDDLE_RETURN_MID '+json.dumps({k:v for k,v in meta.items() if k!='segments'}),flush=True)
    cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
    assert cal['scale']==scale
    Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
    offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
    synthetic()
    for i,j,a,b,x,y in [(idx,idx-1,finish,mid,Y,Z),(idx-1,idx-2,mid,base,Z,X)]:
        assert a['a']==b['a']
        x,y=(v.astype('f4').astype(float) for v in (x,y))
        J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
        distinct=screen_linear_motion(x[:n],y[:n],faces)
        shared=audit_shared_motion(x[:n],y[:n],faces)
        row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
        meta['segments'].append(row)
        print('MIDDLE_RETURN_SEGMENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
            r0,=[q for q in bound['rows'] if (q['fromIndex'],q['toIndex'])==(j,i)]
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
            (items/f'volume-{tag}-return.json').write_text(json.dumps(meta,indent=2)+'\n')
            print('MIDDLE_RETURN_BONE '+json.dumps(dict(indices=[i,j],bone=key,**result)),flush=True)
