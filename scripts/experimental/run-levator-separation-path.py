"""Strict separation continuation from the previous crossing-free pose.
Experimental discrete-pose guard, not continuous collision certification.
Do not accept a crossing, fixed-point error, volume error or non-equilibrium.
"""
import os,json,time
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from local_volume_band import VolumeBand
from local_volume_constraints import log_volume_jacobian
from local_stretch_band import StretchBand
from local_self_separation import SelfSeparation
from surface_crossing_screen import screen
from contact_potential import AugmentedSolid
from cage_solver import minimize
from joint_path import follow

out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
a=np.load(os.environ['QA_SEPARATION_SEED'])
rest=a['rest'];tets=a['tets'];faces=a['faces'];fixed=a['fixed'];classes=a['classes'];center=a['center']
solid=Solid(rest,tets,fixed);bulk=1000.;strength=100.
stretch=StretchBand(solid,strength)
warm_contact=os.environ.get('QA_WARM_CONTACT','0')=='1'
inner_budget=int(os.environ.get('QA_INNER_BUDGET','50'))
assert inner_budget in (50,100,150)
initial_volume_rho=int(os.environ.get('QA_INITIAL_VOLUME_RHO','300'))
assert initial_volume_rho in (300,1000)
framesfile=Path(os.environ['QA_FRAME_FILE']);frames=json.loads(framesfile.read_text())['frames']
assert len(frames)==161
frame_mode=os.environ.get('QA_FRAME_MODE','research-preview')
assert frame_mode in ('research-preview','actual-normal')
assert all(f['index']==i and f['elev']==i*.375 and f['neck']==i*.375 and f['plane']==40 and f['backend']==('qa-additive-preview' if frame_mode=='research-preview' and f['elev']>40 else 'validated-field') for i,f in enumerate(frames))
Q=np.array([[-1,0,0],[0,0,1],[0,1,0]],float);keys=['C1','C2','C3','C4','scapula']
def target(i):
    f=frames[i];s=f['scale'];o=np.asarray(f['sourceOrigin']);shift=np.array([0,1.70,.08])
    world=(rest[fixed]+center-o)@Q.T*s+shift;moved=np.empty_like(world)
    for k,key in enumerate(keys):
        mask=classes[fixed]==k;b=f['bones'][key]
        moved[mask]=Rotation.from_quat(b['q']).apply(world[mask]-b['rest'])+b['p']
    return ((moved-shift)/s)@Q+o-center
def same_mesh(d):
    for k in ['rest','tets','faces','fixed','classes','center']:assert np.array_equal(a[k],d[k]),k
def detail_map(details):return {tuple(d['pair']):d for d in details}
def metrics(z,index):
    E,g,J=solid.evaluate(z,bulk);assert np.isfinite(E) and J.min()>1e-9
    s=np.linalg.svd(solid.edges(z)@solid.inverse,compute_uv=False)
    return {'index':index,'elev':index*.375,'JRange':[float(J.min()),float(J.max())],'outsideVolumeCount':int(((J<.95)|(J>1.05)).sum()),'principalStretchRange':[float(s.min()),float(s.max())],'maxConditionF':float(np.max(s[:,0]/s[:,-1])),'pinErrorMm':float(np.linalg.norm(z[fixed]-target(index),axis=1).max())}
def equilibrium(z,v,c,contact):
    _,g,_=solid.evaluate(z,bulk)
    band=VolumeBand(solid,300);_,A=log_volume_jacobian(solid,z,band.cells)
    g+=(A.T@(band.weights*(v[1]-v[0]))).reshape(z.shape)
    g+=stretch.evaluate(z)[1]
    g-=(contact.A.T@(contact.weights*c)).reshape(z.shape)
    return float(np.linalg.norm(solid.factor.solve(g[solid.free]),axis=1).max())
start_index=int(a['index']);start_nodes=a['nodes'].copy()
v=a['multipliers'].copy();assert v.shape==(2,len(tets))
assert metrics(start_nodes,start_index)['outsideVolumeCount']==0
assert metrics(start_nodes,start_index)['pinErrorMm']<1e-9
assert not screen(start_nodes,faces)[0]
mode=os.environ['QA_MODE'];assert mode in ('polish','advance')
if mode=='polish':
    assert start_index==88
    ref=np.load(os.environ['QA_REFERENCE']);original=np.load(os.environ['QA_ORIGINAL'])
    same_mesh(ref);same_mesh(original)
    assert int(ref['index'])==80 and int(original['index'])==88
    pairs,_=screen(original['nodes'],faces)
    contact=SelfSeparation(solid,faces,ref['nodes'],original['nodes'],pairs,100.)
    c=contact.update(start_nodes)
else:
    details=json.loads(str(a['separationDetails']))
    pairs=set(detail_map(details))
    c=a['separationMultipliers'].copy()
    contact=SelfSeparation(solid,faces,start_nodes,start_nodes,pairs,100.,details=detail_map(details))
    assert contact.violation(start_nodes).max(initial=0)<=1e-6
assert equilibrium(start_nodes,v,c,contact)<.001
effective={'v':v,'c':c,'details':contact.details}
def save(z,index,name):
    np.savez_compressed(out/name,nodes=z,rest=rest,tets=tets,faces=faces,fixed=fixed,classes=classes,index=index,center=center,multipliers=effective['v'],separationMultipliers=effective['c'],separationDetails=json.dumps(effective['details']))
def solve(z,index,reference,initial_pairs,initial_details,initial_v,initial_c):
    pairs=set(initial_pairs);details=detail_map(initial_details)
    p=initial_v.copy();mu={pair:initial_c[i*9:(i+1)*9].copy() for i,pair in enumerate(sorted(pairs))}
    rows=[];initial=z.copy()
    for iteration in range(12):
        # Only new crossing pairs get new axes. Existing axes stay fixed.
        crossing,_=screen(z,faces)
        new=crossing-pairs
        if new:
            try:added=SelfSeparation(solid,faces,reference,initial,new,100.)
            except ValueError as exc:return None,{'converged':False,'reason':str(exc),'stages':rows}
            n0=len(pairs);pairs.update(new)
            if n0:
                for k in mu:mu[k]*=len(pairs)/n0
            for entry in added.details:details[tuple(entry['pair'])]=entry;mu[tuple(entry['pair'])]=np.zeros(9)
        cm=np.concatenate([mu[k] for k in sorted(pairs)]) if pairs else np.zeros(0)
        schedule=[300,1000,3000,10000] if initial_volume_rho==300 else [1000,3000,10000]
        rho_v=schedule[min(iteration,len(schedule)-1)]
        rho_c=100.
        contact=SelfSeparation(solid,faces,reference,initial,pairs,rho_c,multipliers=cm,details=details)
        if contact.fixedConflictCount:return None,{'converged':False,'reason':'fixed-conflict','stages':rows}
        band=VolumeBand(solid,rho_v,multipliers=p)
        aug=AugmentedSolid(solid,[band,stretch,contact])
        clock=time.monotonic();trial,info=minimize(aug,z,bulk=bulk,iterations=inner_budget,tolerance_mm=.001)
        pp=band.update(trial);cc=contact.update(trial)
        residual=equilibrium(trial,pp,cc,contact)
        m=metrics(trial,index)
        crossings,_=screen(trial,faces)
        row={**m,'iteration':iteration+1,'rhoVolume':rho_v,'rhoContact':rho_c,'pairCount':len(pairs),'crossingCount':len(crossings),'maxSeparationViolationMm':float(contact.violation(trial).max(initial=0)),'residualMm':residual,'innerConverged':info['converged'],'seconds':time.monotonic()-clock}
        rows.append(row);print('LEVATOR_SEPARATION_PATH_STAGE '+json.dumps(row),flush=True)
        if not info['converged'] or residual>=.001 or m['pinErrorMm']>=1e-9:
            return None,{'converged':False,'reason':'equilibrium-failed','stages':rows}
        z=trial;p=pp;mu={k:cc[i*9:(i+1)*9].copy() for i,k in enumerate(sorted(pairs))}
        if not crossings and m['outsideVolumeCount']==0 and row['maxSeparationViolationMm']<=1e-6:
            return (z,{'v':p,'c':cc,'details':contact.details}),{**row,'converged':True,'reason':'sampled-guard','stages':rows}
    return None,{'converged':False,'reason':'schedule-exhausted','stages':rows}
if mode=='polish':
    result,report=solve(start_nodes,start_index,start_nodes,pairs,contact.details,v,c)
    if result is not None:
        z,effective=result;save(z,start_index,'segment-end.npz')
    summary={'mode':mode,'completed':result is not None,'index':start_index,'report':report}
else:
    destinations=[int(i) for i in os.environ['QA_DESTINATIONS'].split(',')]
    assert destinations and all(0<=i<len(frames) for i in destinations)
    def solve_at(z,previous,index):
        global effective
        initial,_=coupled_boundary_predictor(solid,z,target(index),bulk)
        J=np.linalg.det(solid.edges(initial)@solid.inverse)
        if not np.isfinite(J).all() or J.min()<=1e-9:return z,{'converged':False,'reason':'nonpositive-predictor'}
        old_pairs=set(detail_map(effective['details']))
        # Recompute separating axes using the most recent crossing-free accepted pose.
        # Optionally use previous nonnegative multipliers as an initial guess
        # on the new axes. They are not transferred physical forces; every
        # accepted pose independently rechecks the new equilibrium/guard.
        try:new_contact=SelfSeparation(solid,faces,z,initial,old_pairs,100.)
        except ValueError as exc:return z,{'converged':False,'reason':str(exc)}
        guess=effective['c'].copy() if warm_contact else np.zeros(len(old_pairs)*9)
        result,report=solve(initial,index,z,old_pairs,new_contact.details,effective['v'],guess)
        if result is None:return z,report
        candidate,effective=result
        return candidate,report
    def on_accept(z,index,accepted,rejected):
        save(z,index,f'accepted-{len(accepted):03d}-index-{index:03d}.npz')
    z,path=follow(start_nodes,start_index,destinations,solve_at,on_accept)
    if path['completed']:save(z,path['index'],'segment-end.npz')
    summary={'mode':mode,'completed':path['completed'],'index':path['index'],'path':path}
summary.update(frameMode=frame_mode,productAccepted=False,continuousCollisionCertified=False,boneContactEvaluated=False,stretchStrength=strength,warmContactInitialGuess=warm_contact,innerBudget=inner_budget,initialVolumeRho=initial_volume_rho)
(out/'report.json').write_text(json.dumps(summary,indent=2)+'\n')
print('LEVATOR_SEPARATION_PATH_REPORT '+json.dumps(summary),flush=True)
if not summary['completed']:raise SystemExit(2)
