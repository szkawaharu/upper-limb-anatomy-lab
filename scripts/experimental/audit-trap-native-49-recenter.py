"""Resume at verified 45 degrees and solve coupled neighboring volume constraints."""
import hashlib, json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
from volumetric_reference import Solid
from material_pose import boundary_targets
from sparse_volume_blocks import repair_blocks
from repair_sweep_endpoint import repair_sweep_endpoint
from coupled_tet_frontier import repair_coupled_volume
from volumetric_preconditioner import coupled_boundary_predictor
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
from actual_bone_contact import ActualBoneContact,atlas_bones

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
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)

root=items/'wide-rig'
gridfile=root/'targets.json'
grid_sha=sha(gridfile)
assert grid_sha=='be5c21145a878cd3978327de6cb6fffaba002546eb7af6ed026849c65346b871'
grid=read(gridfile); ps=grid['poses'][:29]
assert grid['worldUnitsPerMm']==scale and [q['elev'] for q in ps]==[45+i/4 for i in range(29)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    a=read(root/f'rig-bound-{label}.json')
    assert a['bone']==label and a['gridSha256']==grid_sha
    assert all(a['poses'][str(i)]==pose[key] for i,pose in enumerate(ps))
    reserve[key]=[round(float(np.ceil(z['pointBoundMm']*1000)/1000),3) for z in a['rows'][:28]]
    assert len(reserve[key])==28 and max(reserve[key])<=.004



old=items/'previous'
manifest=read(old/'wide-study.json')
assert manifest['lastDegree']==49 and manifest['gridSha256']=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
assert [r['elev'] for r in manifest['rows']]==[49,49.5]
assert manifest['rows'][0]['canSeedNextDiagnostic'] and manifest['rows'][0]['selectedTrendFraction']==.2 and not manifest['rows'][1]['canSeedNextDiagnostic']
assert manifest['file']=='45-52-staged.npz'
src=old/manifest['file']
assert sha(src)==manifest['sha256'] and manifest['inheritedShapeSha256']=='68c40db1c2b0d34aa03d597fddbfd5a06724083e3373d9c15800248baef064a9'
with np.load(src,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],[45,45.5,46,46.5,47,47.5,48,48.5,49]) and np.array_equal(faces,f['faces'])
    packed=[x.copy() for x in f['nodes']]
    angles=f['angles'].tolist()
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert all(np.linalg.norm(x[fixed]-pins(ps[2*i]),axis=1).max()<1e-8 for i,x in enumerate(packed))
patch=np.unique(faces[[41313,41314,41323,41329]])
assert patch.tolist()==[2659,2660,2662,2663,2667,2670] and (classes[patch]<0).all()
anchor=packed[0][patch].copy()
relative=anchor-anchor.mean(0)
lock=np.union1d(solid.fixed,patch)

local=Solid(rest,c['tets'],lock,element_weights=c['weights'])
lock_attach_idx=np.searchsorted(lock,fixed)
lock_patch_idx=np.searchsorted(lock,patch)
def prelock(previous,current,target,gain):
    desired=current[lock].copy()
    desired[lock_attach_idx]=target
    centroid=current[patch].mean(0)+gain*(current[patch]-previous[patch]).mean(0)
    desired[lock_patch_idx]=centroid+relative
    return local.predict_boundary(current+gain*(current-previous),desired)
F=lambda z:solid.edges(z.astype('f4').astype(float))@solid.inverse
bad=lambda j:int(((j<.95)|(j>1.05)).sum())
def report(z):
    A=F(z); j=np.linalg.det(A); s=np.linalg.svd(A,compute_uv=False)
    return dict(nonpositive=int((j<=1e-9).sum()),outsideFloat32=bad(j),minJ=float(j.min()),maxJ=float(j.max()),
                minStretch=float(s[:,-1].min()),maxStretch=float(s[:,0].max()),
                extremeCount=int(((s[:,-1]<.2)|(s[:,0]>5)).sum()))

area=items/'wide-study'; area.mkdir(exist_ok=True)
summary=dict(gridSha256=grid_sha,inheritedShapeSha256=sha(src),acceptedForRelease=False,rows=[])
as32=lambda x:x.astype('f4').astype(float)
def rebalance(start):
    x=start.copy()
    hist=[]
    cell=local.tets
    xyz=cell[:,:,None]*3+np.arange(3)
    free=(local.free[:,None]*3+np.arange(3)).ravel()
    grads=np.concatenate((-local.inverse.sum(1)[:,None,:],local.inverse),axis=1)
    rid=np.broadcast_to(np.arange(len(cell))[:,None,None],xyz.shape)
    score=lambda v:float(np.linalg.norm(np.maximum(np.abs(v-1)-.045,0)))
    for k in range(8):
        A=F(x)
        J=np.linalg.det(A)
        if bad(J)==0 or J.min()<=0:break
        coeff=np.einsum('tij,taj->tai',np.linalg.inv(A).transpose(0,2,1),grads)*J[:,None,None]
        goal=np.clip(J,.961,1.039)-J
        weights=np.where(np.abs(J-1)>.038,1.,.21)
        M=coo_matrix(((coeff*weights[:,None,None]).ravel(),(rid.ravel(),xyz.ravel())),
                     shape=(len(cell),x.size)).tocsr()[:,free]
        delta=lsmr(M,goal*weights,damp=.2,atol=2e-5,btol=2e-5,maxiter=180)[0].reshape(-1,3)
        peak=np.linalg.norm(delta,axis=1).max()
        if not np.isfinite(peak) or peak<=0:break
        delta*=min(1.,.012/peak)
        candidates=[]
        for rate in (1.,.5,.25):
            y=x.copy();y[local.free]+=rate*delta
            if np.linalg.norm(y-start,axis=1).max()>.025:continue
            jy=np.linalg.det(F(y))
            v=score(jy)
            if jy.min()>0 and v<score(J):candidates.append((v,bad(jy),y))
        if not candidates:break
        v,b,x=min(candidates,key=lambda q:q[:2])
        hist.append(dict(outside=b,score=v))
    assert np.array_equal(x[local.fixed],start[local.fixed])
    return x,hist

def center_shape(seed):
    cell=local.tets
    xyz=cell[:,:,None]*3+np.arange(3)
    rid=np.broadcast_to(np.arange(len(cell))[:,None,None],xyz.shape)
    free=(local.free[:,None]*3+np.arange(3)).ravel()
    grads=np.concatenate((-local.inverse.sum(1)[:,None,:],local.inverse),axis=1)
    score=lambda j:float(np.linalg.norm(np.maximum(np.abs(j-1)-.035,0)))
    x=seed.copy(); log=[]
    for _ in range(30):
        a=F(x);j=np.linalg.det(a)
        stop=score(j)
        if stop<=1e-7:break
        grad=np.einsum('tij,taj->tai',np.linalg.inv(a).transpose(0,2,1),grads)*j[:,None,None]
        out=np.clip(j,.966,1.034)-j
        weights=np.where(np.abs(j-1)>.035,1.,.28)
        M=coo_matrix(((grad*weights[:,None,None]).ravel(),(rid.ravel(),xyz.ravel())),
                     shape=(len(cell),x.size)).tocsr()[:,free]
        inv=1/np.maximum(np.sqrt(np.asarray(M.power(2).sum(axis=0)).ravel()),.15)
        d=(lsmr(M.multiply(inv).tocsr(),out*weights,damp=.08,maxiter=240,atol=5e-6,btol=5e-6)[0]*inv).reshape(-1,3)
        peak=np.linalg.norm(d,axis=1).max()
        if not np.isfinite(peak) or peak<=0:break
        d*=min(1.,.006/peak)
        choices=[]
        for rate in (1.,.5,.25,.125,.0625):
            dy=x[local.free]-seed[local.free]+rate*d
            dy*=np.minimum(1.,.027/np.maximum(np.linalg.norm(dy,axis=1),1e-30))[:,None]
            y=x.copy();y[local.free]=seed[local.free]+dy
            jy=np.linalg.det(F(y))
            q=score(jy)
            if q<stop and bad(jy)==0:choices.append((q,y,jy))
        if not choices:break
        q,x,j=min(choices,key=lambda t:t[0])
        log.append(dict(score=q,nearBand=int((np.abs(j-1)>.045).sum())))
        if stop-q<1e-8:break
    assert np.array_equal(x[lock],seed[lock])
    j0,j1=(np.linalg.det(F(v)) for v in (seed,x))
    v=certify(F(seed),F(x))
    distinct=screen_linear_motion(as32(seed[:n]),as32(x[:n]),faces)
    shared=audit_shared_motion(as32(seed[:n]),as32(x[:n]),faces)
    bone=contact.scan(x,ps[16])[0]
    use=bool(log and score(j1)<score(j0) and v['allElementsWithinGuard'] and
         distinct['allNonadjacentPairsSeparatedByScreen'] and shared['allSharedPairsSeparatedBeyondSharedFeature']
         and max(b['maxDepthIncreaseMm'] for b in bone)<.05)
    return x,dict(canSeedDiagnostic=use, nearBandBefore=int((np.abs(j0-1)>.045).sum()),
                  nearBandAfter=int((np.abs(j1-1)>.045).sum()),log=log,
                  sweptVolumeUnresolved=v['unresolvedIds'],
                  distinct=distinct['unresolvedCount'],
                  shared=sum(g['unresolvedCount'] for g in shared['groups']),
                  sampledBone=bone, correctionMm=float(np.linalg.norm(x-seed,axis=1).max()))

centered,diagnostic=center_shape(packed[-1])
summary['same49Recenter']=diagnostic
print('EDGE_49_RECENTER '+json.dumps(diagnostic),flush=True)
if diagnostic['canSeedDiagnostic']:
    np.save(area/'centered-49-diagnostic.npy',centered)
else:
    (area/'wide-study.json').write_text(json.dumps(summary,indent=2)+'\\n')
    raise SystemExit(0)

for i,pose in enumerate(ps[17:],17):
    prev00,prev0,prev=packed[-3:]
    if i==17:prev=centered
    target=pins(pose)
    trial=[]
    row=dict(index=i,elev=pose['elev'],trials=trial,canSeedNextDiagnostic=False)
    selected=None
    # The last correction can contaminate a one-step rate estimate. Test a
    # two-step average, the constrained metric, and symmetric blends.
    goal=prev[lock].copy()
    goal[lock_attach_idx]=target
    averaged=(packed[-1]-prev00)*(.25/(angles[-1]-angles[-3]))
    goal[lock_patch_idx]=prev[patch].mean(0)+averaged[patch].mean(0)+relative
    trend=local.predict_boundary(prev+averaged,goal)
    metric,_=coupled_boundary_predictor(local,prev,goal,2500.)
    for gain in (.20,.0,.40):
        predict=(1-gain)*metric+gain*trend
        predict[lock]=goal
        assert np.array_equal(predict[fixed],target)
        z=predict.copy()
        reports=[]
        partial=predict.copy()
        global_steps=[]
        if bad(np.linalg.det(F(predict)))>80:partial,global_steps=rebalance(predict)
        for frontier in (False,True,False,True):
            trial_z,stage=repair_blocks(local,partial,frontier=frontier)
            bound=float(np.linalg.norm(trial_z-predict,axis=1).max())
            y0=bad(np.linalg.det(F(partial)))
            y1=bad(np.linalg.det(F(trial_z)))
            if bound<=.035 and y1<y0:partial=trial_z
            tail=endpoint=None
            if bad(np.linalg.det(F(partial)))<=8:
                trial_z,tail=repair_coupled_volume(local,partial,trust=.006,limit=8)
                trial_z,endpoint=repair_sweep_endpoint(local,prev,trial_z,predict)
            else:trial_z=partial
            total=float(np.linalg.norm(trial_z-predict,axis=1).max())
            volume=certify(F(prev),F(trial_z))
            reports.append(dict(frontier=frontier,blocks=len(stage['components']),remaining=stage['remaining'],
                                tail=tail,endpoint=endpoint,maxDisplacementMm=total,
                                remainingSweep=volume['unresolvedIds']))
            if total<=.035 and volume['allElementsWithinGuard']:
                z=trial_z
                break
        repair=dict(stages=reports,globalSteps=global_steps)
        assert np.array_equal(z[lock],predict[lock])
        assert np.array_equal(z[fixed],target)
        numeric=report(z)
        v=certify(F(prev),F(z))
        info=dict(gain=gain,**numeric,sparseRepair=repair,relativeOffsetErrorMm=float(np.abs((z[patch]-z[patch].mean(0))-relative).max()),volumeUnresolved=v['unresolvedIds'])
        trial.append(info)
        if not v['allElementsWithinGuard']:continue
        x,y=as32(prev[:n]),as32(z[:n])
        distinct=screen_linear_motion(x,y,faces)
        shared=audit_shared_motion(x,y,faces)
        info.update(distinctUnresolved=distinct['unresolved'],sharedUnresolved=[g['unresolved'] for g in shared['groups']])
        if not distinct['allNonadjacentPairsSeparatedByScreen'] or not shared['allSharedPairsSeparatedBeyondSharedFeature']:
            continue
        probes=contact.scan(z,pose)[0]
        info['pointContact']=probes
        if max(b['maxDepthIncreaseMm'] for b in probes)>=.05:continue
        quality=max(numeric['maxStretch'],1/numeric['minStretch'])
        candidate=(quality,gain,z)
        if selected is None or candidate[:2]<selected[:2]:selected=candidate
        # Avoid redundant variants once two admissible trajectories exist.
        if sum('pointContact' in t and max(b['maxDepthIncreaseMm'] for b in t['pointContact'])<.05 for t in trial)>=2:break
    if selected is not None:
        quality,gain,z=selected
        assert np.array_equal(z[fixed],target)
        row.update(canSeedNextDiagnostic=True,selectedTrendFraction=gain,worstPrincipalStretchOrInverse=quality)
        packed.append(z.copy())
        angles.append(pose['elev'])
    summary['rows'].append(row)
    print('EDGE_RECENTER_PATH '+json.dumps(row),flush=True)
    if selected is None:break
out=area/'45-52-recenter-diagnostic.npz'
np.savez_compressed(out,nodes=np.asarray(packed),faces=faces,angles=angles)
summary.update(lastDegree=angles[-1],file=out.name,sha256=sha(out))
(area/'wide-study.json').write_text(json.dumps(summary,indent=2)+'\n')
