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
folder=items/'seed'
report=read(folder/'report.json')
# The archived run stopped at its bounded substage, not the full grid.
assert report['completed'] is False and report['productAccepted'] is False
assert report['boundedStageCompleted'] is True and report['boundedTargetIndex']==report['lastAcceptedIndex']==4
assert report['lastAcceptedDeg']==15.75 and report['direction']=='forward'
last=report['rows'][-1]
assert last['passed'] is True and last['index']==4 and last['elev']==15.75
seed=folder/last['file']
assert seed.parent==folder and sha(seed)==last['sha256']=='89604f5144e5d609a89fc07f43f3fb8691089059f027462fac0045f933bfe58c'
with np.load(seed,allow_pickle=False) as a:
    for key,value in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
        assert np.array_equal(a[key],value),key
    X=a['nodes'].copy()
assert sha(folder/'targets.json')==report['frameGridSha256']=='4133ee34982fb9c342d785675524b7fbb9e20c0300d3b165fa5e418746a79483'
old=read(folder/'targets.json')
base=next(t for t in old['poses'] if t['elev']==15.75)
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.linalg.norm(X[fixed]-pins(base),axis=1).max()<1e-9


volume=items/'volume'
rows=read(volume/'high-angle-volume-predictor.json')
r,=[x for x in rows if x['angle']==16 and x['mode']=='corrected-0.25']
end=volume/r['file']
assert end.parent==volume and sha(end)==r['sha256'] and r['outside']==0
with np.load(end,allow_pickle=False) as data:
    assert np.array_equal(faces,data['faces'])
    Y=data['nodes'].copy()
poses=read(volume/'high-angle-rig.json')
assert [p['angle'] for p in poses]==[0,16,30,45,60,90,0]
finish=poses[1]
for k in ('a','b','scapula'):
    ref=next(p for p in old['poses'] if p['elev']==16)
    for v in ('p','q','rest'):
        np.testing.assert_allclose(ref[k][v],finish[k][v],rtol=0,atol=1e-8)
assert np.array_equal(Y[fixed],pins(finish))
finish=ref
assert base['a']==finish['a']
np.testing.assert_allclose(Y[fixed],pins(finish),rtol=0,atol=1e-9)
rigdir=items/'rig-bound'
assert sha(rigdir/'targets.json')==report['frameGridSha256']
assert read(rigdir/'targets.json')==old
evalj,correct=make_volume_corrector(solid)
mid=next(q for q in old['poses'] if q['elev']==15.875)
target=pins(mid)
Z0,lin=coupled_boundary_predictor(solid,Y,target,1000.)
assert np.array_equal(Z0[fixed],target) and evalj(Z0).min()>1e-9
Z,steps=correct(Z0,.15)
assert np.array_equal(Z[fixed],target) and evalj(Z).min()>1e-9
d=Z-(X+Y)*.5
jj=evalj(Z)
sv=np.linalg.svd(solid.edges(Z)@solid.inverse,compute_uv=False)
mid_file=items/'volume-15875-return.npz'
np.savez_compressed(mid_file,nodes=Z,faces=faces)
rel=np.linalg.norm(d[:n],axis=1)
meta=dict(midpointSha256=sha(mid_file),fromDeg=16,toDeg=15.75,midDeg=15.875,
          midpointOutsideVolume=int(((jj<.95)|(jj>1.05)).sum()),midpointMinJ=float(jj.min()),
          midpointMaxJ=float(jj.max()),midpointMinStretch=float(sv.min()),midpointMaxStretch=float(sv.max()),
          divergentFromSimpleReverseP95Mm=float(np.quantile(rel,.95)),divergentMaxMm=float(rel.max()),
          derivativeJumpMaxMmPerDegree=float(16*rel.max()),linearBackwardError=lin['linearBackwardError'],
          attachmentPositionsMatched=True,volumeCorrectionSteps=len(steps),productAccepted=False,segments=[])
print('EDGE_RETURN_MID '+json.dumps({k:v for k,v in meta.items() if k!='segments'}),flush=True)
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
for i,j,a,b,x,y in [(6,5,finish,mid,Y,Z),(5,4,mid,base,Z,X)]:
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    meta['segments'].append(row)
    print('EDGE_RETURN_SEGMENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        (items/'volume-16-return.json').write_text(json.dumps(meta,indent=2)+'\n')
        print('EDGE_RETURN_BONE '+json.dumps(dict(indices=[i,j],bone=key,**result)),flush=True)
