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
assert grid_sha=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
grid=read(gridfile); ps=grid['poses'][30:45]
assert grid['worldUnitsPerMm']==scale and [q['elev'] for q in ps]==[45+i/2 for i in range(15)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    a=read(root/f'rig-bound-{label}.json')
    assert a['bone']==label and a['gridSha256']==grid_sha
    assert all(a['poses'][str(i+30)]==pose[key] for i,pose in enumerate(ps))
    reserve[key]=[round(float(np.ceil(z['pointBoundMm']*1000)/1000),3) for z in a['rows'][30:44]]
    assert len(reserve[key])==14 and max(reserve[key])<.05



old=items/'previous'
manifest=read(old/'wide-study.json')
assert manifest['lastDegree']==49 and manifest['gridSha256']==grid_sha
assert [r['elev'] for r in manifest['rows']]==[49,49.5]
assert manifest['rows'][0]['canSeedNextDiagnostic'] and manifest['rows'][0]['selectedTrendFraction']==.2 and not manifest['rows'][1]['canSeedNextDiagnostic']
assert manifest['file']=='45-52-staged.npz'
src=old/manifest['file']
assert sha(src)==manifest['sha256'] and manifest['inheritedShapeSha256']=='68c40db1c2b0d34aa03d597fddbfd5a06724083e3373d9c15800248baef064a9'
with np.load(src,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],[45,45.5,46,46.5,47,47.5,48,48.5,49]) and np.array_equal(faces,f['faces'])
    packed=[x.copy() for x in f['nodes']]
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert all(np.linalg.norm(x[fixed]-pins(ps[i]),axis=1).max()<1e-8 for i,x in enumerate(packed))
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
def rebalance(start, current=None):
    x=start.copy() if current is None else current.copy()
    hist=[]
    cell=local.tets
    xyz=cell[:,:,None]*3+np.arange(3)
    free=(local.free[:,None]*3+np.arange(3)).ravel()
    grads=np.concatenate((-local.inverse.sum(1)[:,None,:],local.inverse),axis=1)
    rid=np.broadcast_to(np.arange(len(cell))[:,None,None],xyz.shape)
    # Include a margin so that accepting a step is not dependent on float32 rounding.
    score=lambda v:float(np.linalg.norm(np.maximum(np.abs(v-1)-.046,0)))
    for k in range(22):
        A=F(x)
        J=np.linalg.det(A)
        if bad(J)==0 or J.min()<=0:break
        coeff=np.einsum('tij,taj->tai',np.linalg.inv(A).transpose(0,2,1),grads)*J[:,None,None]
        goal=np.clip(J,.958,1.042)-J
        weights=np.where(np.abs(J-1)>.045,1.,np.where(np.abs(J-1)>.038,.36,.15))
        M=coo_matrix(((coeff*weights[:,None,None]).ravel(),(rid.ravel(),xyz.ravel())),
                     shape=(len(cell),x.size)).tocsr()[:,free]
        norms=np.sqrt(np.asarray(M.power(2).sum(axis=0)).ravel())
        inv_scale=1/np.maximum(norms,.15)
        scaled=M.multiply(inv_scale).tocsr()
        delta=(lsmr(scaled,goal*weights,damp=.045,atol=5e-6,btol=5e-6,maxiter=260)[0]*inv_scale).reshape(-1,3)
        peak=np.linalg.norm(delta,axis=1).max()
        if not np.isfinite(peak) or peak<=0:break
        delta*=min(1.,.011/peak)
        baseline=score(J)
        options=[]
        for rate in (1.,.6,.35,.15):
            total=x[local.free]-start[local.free]+rate*delta
            lengths=np.linalg.norm(total,axis=1)
            total*=np.minimum(1.,.029/np.maximum(lengths,1e-30))[:,None]
            y=x.copy();y[local.free]=start[local.free]+total
            vy=np.linalg.det(F(y))
            z=score(vy)
            if vy.min()>0 and z<baseline:options.append((z,bad(vy),y))
        if not options:break
        z,b,x=min(options,key=lambda q:q[:2])
        hist.append(dict(outside=b,score=z))
        if (baseline-z)<5e-9:break
    assert np.array_equal(x[local.fixed],start[local.fixed])
    return x,hist

for i,pose in enumerate(ps[9:],9):
    prev00,prev0,prev=packed[-3:]
    target=pins(pose)
    trial=[]
    row=dict(index=i,elev=pose['elev'],trials=trial,canSeedNextDiagnostic=False)
    selected=None
    # The last correction can contaminate a one-step rate estimate. Test a
    # two-step average, the constrained metric, and symmetric blends.
    goal=prev[lock].copy()
    goal[lock_attach_idx]=target
    averaged=(prev-prev00)*.5
    goal[lock_patch_idx]=prev[patch].mean(0)+averaged[patch].mean(0)+relative
    trend=local.predict_boundary(prev+averaged,goal)
    metric,_=coupled_boundary_predictor(local,prev,goal,2500.)
    # Fit incremental rigid orientation to the surrounding free mesh.
    # The source patch keeps its shape and never participates in the fit.
    touching=np.isin(local.tets,patch).any(axis=1)
    ring=np.intersect1d(np.unique(local.tets[touching]),local.free)
    assert len(ring)>=3 and not np.isin(ring,patch).any()
    a=prev[ring]-prev[ring].mean(0)
    b=metric[ring]-metric[ring].mean(0)
    u,sigma,vt=np.linalg.svd(a.T@b)
    u[:,-1]*=np.linalg.det(u@vt)
    rotation=u@vt
    assert sigma[-1]>0 and np.linalg.det(rotation)>.999999999
    old_patch=prev[patch]-prev[patch].mean(0)
    rotated_goal=goal.copy()
    rotated_goal[lock_patch_idx]=goal[lock_patch_idx].mean(0)+old_patch@rotation
    rotated_metric=None
    for gain,mode in ((.2,'transported'),(.2,'prior'),(0.,'transported'),(0.,'prior')):
        if mode=='transported':
            if rotated_metric is None:
                rotated_metric,_=coupled_boundary_predictor(local,prev,rotated_goal,2500.)
            rotated_trend=local.predict_boundary(prev+averaged,rotated_goal)
            predict=(1-gain)*rotated_metric+gain*rotated_trend
            predict[lock]=rotated_goal
        else:
            carry_goal=goal.copy()
            # Do not snap orientation back on later poses in this study.
            carry_goal[lock_patch_idx]=goal[lock_patch_idx].mean(0)+old_patch
            carry_metric,_=coupled_boundary_predictor(local,prev,carry_goal,2500.)
            carry_trend=local.predict_boundary(prev+averaged,carry_goal)
            predict=(1-gain)*carry_metric+gain*carry_trend
            predict[lock]=carry_goal
        assert np.array_equal(predict[fixed],target)
        z=predict.copy()
        reports=[]
        partial,global_steps=rebalance(predict)
        for frontier in (False,True,False,True):
            trial_z,stage=repair_blocks(local,partial,frontier=frontier)
            bound=float(np.linalg.norm(trial_z-predict,axis=1).max())
            y0=bad(np.linalg.det(F(partial)))
            y1=bad(np.linalg.det(F(trial_z)))
            if bound<=.029 and y1<y0:partial=trial_z
            if frontier and bad(np.linalg.det(F(partial)))>0:
                polished,extra=rebalance(predict,partial)
                global_steps.extend(extra)
                if bad(np.linalg.det(F(polished)))<bad(np.linalg.det(F(partial))):partial=polished
            tail=endpoint=None
            if bad(np.linalg.det(F(partial)))<=32:
                trial_z,tail=repair_coupled_volume(local,partial,trust=.006,limit=32)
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
        info=dict(gain=gain,patchMode=mode,**numeric,sparseRepair=repair,patchPairDistanceErrorMm=float(np.abs(np.linalg.norm(z[patch,None]-z[None,patch],axis=2)-np.linalg.norm(anchor[:,None]-anchor[None,:],axis=2)).max()),volumeUnresolved=v['unresolvedIds'])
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
        candidate=(quality,gain,mode,z)
        if selected is None or candidate[:3]<selected[:3]:selected=candidate
        # Avoid redundant variants once two admissible trajectories exist.
        if sum('pointContact' in t and max(b['maxDepthIncreaseMm'] for b in t['pointContact'])<.05 for t in trial)>=2:break
    if selected is not None:
        quality,gain,mode,z=selected
        assert np.array_equal(z[fixed],target)
        row.update(canSeedNextDiagnostic=True,selectedTrendFraction=gain,selectedPatchMode=mode,worstPrincipalStretchOrInverse=quality)
        packed.append(z.copy())
    summary['rows'].append(row)
    print('EDGE_BALANCED_PATH '+json.dumps(row),flush=True)
    if selected is None:break
out=area/'45-52-balanced.npz'
np.savez_compressed(out,nodes=np.asarray(packed),faces=faces,angles=[p['elev'] for p in ps[:len(packed)]])
summary.update(lastDegree=ps[len(packed)-1]['elev'],file=out.name,sha256=sha(out))
(area/'wide-study.json').write_text(json.dumps(summary,indent=2)+'\n')
