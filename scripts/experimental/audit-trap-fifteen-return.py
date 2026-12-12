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
r=items
digest=sha
sha15='5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040'
folder=r/'fifteen'
[sp]=[path for path in folder.rglob('*.npz') if digest(path)==sha15]
quarter=r/'quarter'
rep=read(quarter/'report.json')
assert rep['lastAcceptedDeg']==15.25
[rec]=[q for q in rep['rows'] if q['elev']==15.25 and q['passed'] is True]
qp=quarter/rec['file']
assert qp.parent==quarter and digest(qp)==rec['sha256']
grid=quarter/'targets.json'
assert digest(grid)=='c5008834ba4547ee505d83840ab4718a889612bba4c2278472fe4578d627ad9c'
ps={a['elev']:a for a in read(grid)['poses']}

pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
base,mid,finish=(ps[x] for x in (15.,15.125,15.25))
assert base['a']==mid['a']==finish['a']
for pose,path in ((base,sp),(finish,qp)):
    with np.load(path,allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces)
        q=z['nodes'].copy()
        assert len(q)==len(rest)
        np.testing.assert_allclose(q[fixed],pins(pose),rtol=0,atol=1e-9)
    if pose['elev']==15.: X=q
    else: Y=q
rigdir=items/'rig-bound'
report={'frameGridSha256':digest(grid)}
assert sha(rigdir/'targets.json')==report['frameGridSha256']
evalj,correct=make_volume_corrector(solid)
target=pins(mid)
Z0,lin=coupled_boundary_predictor(solid,Y,target,1000.)
assert np.array_equal(Z0[fixed],target) and evalj(Z0).min()>1e-9
Z,steps=correct(Z0,.15)
assert np.array_equal(Z[fixed],target) and evalj(Z).min()>1e-9
d=Z-(X+Y)*.5
jj=evalj(Z)
sv=np.linalg.svd(solid.edges(Z)@solid.inverse,compute_uv=False)
mid_file=items/'volume-15125-return.npz'
np.savez_compressed(mid_file,nodes=Z,faces=faces)
rel=np.linalg.norm(d[:n],axis=1)
meta=dict(midpointSha256=sha(mid_file),fromDeg=15.25,toDeg=15,midDeg=15.125,
          midpointOutsideVolume=int(((jj<.95)|(jj>1.05)).sum()),midpointMinJ=float(jj.min()),
          midpointMaxJ=float(jj.max()),midpointMinStretch=float(sv.min()),midpointMaxStretch=float(sv.max()),
          divergentFromSimpleReverseP95Mm=float(np.quantile(rel,.95)),divergentMaxMm=float(rel.max()),
          derivativeJumpMaxMmPerDegree=float(16*rel.max()),linearBackwardError=lin['linearBackwardError'],
          attachmentPositionsMatched=True,volumeCorrectionSteps=len(steps),productAccepted=False,segments=[])
print('FIFTEEN_RETURN_MID '+json.dumps({k:v for k,v in meta.items() if k!='segments'}),flush=True)
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
assert cal['scale']==scale
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float)
offset=np.asarray(cal['landmarks']['SC'])/scale-Q@np.array([-14.91024,-129.66467,1341.37453])
synthetic()
for i,j,a,b,x,y in [(2,1,finish,mid,Y,Z),(1,0,mid,base,Z,X)]:
    assert a['a']==b['a']
    x,y=(v.astype('f4').astype(float) for v in (x,y))
    J=certify(solid.edges(x)@solid.inverse,solid.edges(y)@solid.inverse)
    distinct=screen_linear_motion(x[:n],y[:n],faces)
    shared=audit_shared_motion(x[:n],y[:n],faces)
    row=dict(indices=[i,j],volume=J,distinct=distinct,shared=shared,bones={})
    meta['segments'].append(row)
    print('FIFTEEN_RETURN_SEGMENT '+json.dumps(dict(indices=[i,j],volume=J['allElementsWithinGuard'],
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
        (items/'volume-15-return.json').write_text(json.dumps(meta,indent=2)+'\n')
        print('FIFTEEN_RETURN_BONE '+json.dumps(dict(indices=[i,j],bone=key,**result)),flush=True)
