"""Audit unchanged v0.77 pilot endpoints. Separate numerical linear-motion
and static actual-clavicle screens. Neither represents actual joint motion.
"""
import os,json,hashlib
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from linear_volume_band import certify,synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from material_pose import boundary_targets,material_to_bone

src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
mode=os.environ['QA_AUDIT'];assert mode in ('motion','clavicle')
pilot=json.loads((src/'report.json').read_text())
assert pilot['allDiscreteMaterialGuardsPassed'] and not pilot['productAccepted']
meta=json.loads(Path('tests/fixtures/v076-trap-upper-reference/metadata.json').read_text())
assert pilot['fixtureSha256']==meta['sha256']
c=np.load(src/'reference/cage.npz');rest=c['nodes'];faces=c['sourceFaces']
fixed=np.flatnonzero(c['classes']>=0);n=len(c['sourcePoints'])
solid=Solid(rest,c['tets'],fixed,element_weights=c['weights'])
frames=[(0,rest)];hashes={}
for pose in meta['poses']:
    e=pose['elev'];path=src/f'material-only-e{e}.npz'
    hashes[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
    with np.load(path) as a:
        for k,v in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed)]:assert np.array_equal(a[k],v),k
        z=a['nodes'].copy()
    target=boundary_targets(rest,fixed,c['classes'],pose,c['centerWorld'],float(c['worldUnitsPerMm']))
    assert np.linalg.norm(z[fixed]-target,axis=1).max()<1e-9
    frames.append((e,z))
report=dict(mode=mode,sourceRunId=46894433693,fixtureSha256=meta['sha256'],snapshotHashes=hashes,
            productAccepted=False,actualJointPathValidated=False,exactArithmeticCertified=False,rows=[])
def save():
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
def compact(row):
    print('V077_ENDPOINT_AUDIT '+json.dumps(row),flush=True)

if mode=='motion':
    synthetic()
    for (a,x),(b,y) in zip(frames,frames[1:]):
        for storage in ('float64','float32'):
            u=x if storage=='float64' else x.astype(np.float32).astype(float)
            v=y if storage=='float64' else y.astype(np.float32).astype(float)
            J=certify(solid.edges(u)@solid.inverse,solid.edges(v)@solid.inverse)
            distinct=screen_linear_motion(u[:n],v[:n],faces)
            shared=audit_shared_motion(u[:n],v[:n],faces)
            row=dict(fromDeg=a,toDeg=b,storage=storage,volume=J,distinct=distinct,shared=shared,
                maxSurfaceDisplacementMm=float(np.linalg.norm(v[:n]-u[:n],axis=1).max()),
                passed=J['allElementsWithinGuard'] and distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature'])
            report['rows'].append(row);save()
            compact(dict(fromDeg=a,toDeg=b,storage=storage,volumeUnresolved=J['unresolvedCount'],
                nonadjacentUnresolved=distinct['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in shared['groups']),
                bounds=J['certifiedBounds'],maxSurfaceDisplacementMm=row['maxSurfaceDisplacementMm'],passed=row['passed']))
    report['allLinearIntervalsPassed']=all(r['passed'] for r in report['rows'])
    report['boneContactEvaluated']=False
else:
    from actual_bone_contact import atlas_bones
    coverage=json.loads(Path('scripts/experimental/contact-bone-sets.json').read_text())['models'][meta['id']]
    cal=json.loads(Path('docs/validation/v076/source-bones/browser-numeric/rig-calibration.json').read_text())
    bones=atlas_bones(coverage,cal,c['centerWorld'],float(c['worldUnitsPerMm']))
    edges=np.unique(np.sort(np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]),axis=1),axis=0)
    def samples(z):
        return (z[:n],z[edges].mean(1),z[faces].mean(1))
    def depth(bone,p):
        return np.concatenate([bone['query'](p[i:i+1024])[0] for i in range(0,len(p),1024)])
    for bone in bones:
        baseline=[depth(bone,p) for p in samples(rest)]
        for (e,z),pose in zip(frames[1:],meta['poses']):
            assert e==pose['elev']
            R,t=material_to_bone(pose,bone['key'],c['centerWorld'],float(c['worldUnitsPerMm']))
            for kind,p,base in zip(('vertex','edge-midpoint','face-centroid'),samples(z),baseline):
                d=depth(bone,p@R+t);inc=d-base
                row=dict(elev=e,bone=bone['boneId'],boneSha256=bone['sha256'],kind=kind,samples=len(p),
                    baselineMaxDepthMm=float(base.max()),maxDepthMm=float(d.max()),
                    maxDepthIncreaseMm=float(inc.max()),worstSample=int(inc.argmax()),
                    overGuardCount=int((inc>.1).sum()),passed=bool(inc.max()<=.1))
                report['rows'].append(row);save();compact(row)
    report['allStaticSampledBoneGuardsPassed']=all(r['passed'] for r in report['rows'])
    report['boneCoverage']=coverage
    report['fullTriangleBoneDepthCertified']=False
    report['continuousBoneContactCertified']=False
save()
print('V077_ENDPOINT_SUMMARY '+json.dumps({k:v for k,v in report.items() if k!='rows'}),flush=True)
