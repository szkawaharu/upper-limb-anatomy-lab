"""Shared offline local-volume band continuation, not a production solver.
No muscle-specific parameters, pin relaxation, cell removal or mesh edits.
Failed candidate returns the original input; diagnostics retain the failure.
Bone and self-contact are separate required gates before any adoption.
"""
import json
import numpy as np
from cage_solver import minimize
from contact_potential import AugmentedSolid
from local_volume_band import VolumeBand
from local_stretch_band import StretchBand
from local_volume_constraints import log_volume_jacobian

def metrics(solid,x):
    F=solid.edges(x)@solid.inverse
    J=np.linalg.det(F)
    if not np.isfinite(J).all() or np.any(J<=1e-9):
        raise ValueError('Nonpositive material configuration')
    s=np.linalg.svd(F,compute_uv=False)
    return dict(JRange=[float(J.min()),float(J.max())],
                outsideVolumeCount=int(((J<.95)|(J>1.05)).sum()),
                globalVolumeRatio=float(np.dot(solid.weights,J)),
                principalStretchRange=[float(s.min()),float(s.max())],
                maxConditionF=float(np.max(s[:,0]/s[:,-1])))

def solve_band(solid,initial,*,bulk=1000.,iterations=150,outer_steps=12,contact=None,target=None,path_reference=None,path_cells=(),stretch_strength=100.,equilibrium_tolerance_mm=.001,path_destination=None,rho_schedule=None,trace=False,stretch_weight_scale=None):
    if not np.isfinite(stretch_strength) or stretch_strength<=0:
        raise ValueError('Stretch strength must be finite and positive')
    if not np.isfinite(equilibrium_tolerance_mm) or not 0 < equilibrium_tolerance_mm <= .001:
        raise ValueError('Equilibrium tolerance must be positive and no looser than 0.001 mm')
    default_rhos=(300.,1000.,3000.,10000.)
    rhos=tuple(rho_schedule) if rho_schedule is not None else default_rhos
    if not (rhos and all(np.isfinite(r) and r>0 for r in rhos) and
            all(x<y for x,y in zip(rhos,rhos[1:])) and rhos[0]==300. and rhos[-1]==10000.):
        raise ValueError('Invalid bounded penalty continuation')
    x=initial.copy()
    pins=x[solid.fixed].copy()
    baseline=metrics(solid,x)
    fixed_cells=np.all(np.isin(solid.tets,solid.fixed),axis=1)
    J=np.linalg.det(solid.edges(x)@solid.inverse)
    conflict=np.flatnonzero(fixed_cells&((J<.95)|(J>1.05)))
    rows=[]
    path_enabled=path_reference is not None
    active=set(map(int,path_cells))
    path_times=(.25,.5,.75)
    if path_destination is not None and not path_enabled:
        raise ValueError('A destination requires a path reference')
    anchors=[]
    if path_enabled:
        from interpolated_volume_band import InterpolatedVolumeBand
        from linear_volume_band import certify
        anchors=[np.asarray(z,float).copy() for z in (path_reference,path_destination) if z is not None]
        for ref in anchors:
            assert ref.shape==x.shape and np.isfinite(ref).all()
            assert metrics(solid,ref)['outsideVolumeCount']==0
        assert all(0<=i<len(solid.tets) for i in active)
    elif active:
        raise ValueError('Path cells require a reference frame')
    path_state={(side,t):{} for side in range(len(anchors)) for t in path_times}
    if (contact is None)!=(target is None):
        raise ValueError('Contact and target must be supplied together')
    penalty=contact.initial_penalty if contact is not None else None
    def result(ok,reason):
        return (x.copy() if ok else initial.copy()),dict(
            converged=ok,reason=reason,baseline=baseline,stages=rows,stretchStrength=float(stretch_strength),
            fixedConflictCount=len(conflict),fixedConflictIds=conflict.tolist(),
            rolledBack=not ok,productAccepted=False,boneContactEvaluated=contact is not None,
            selfCollisionEvaluated=False,volumeGuard=[.95,1.05],
            residualGuardMm=float(equilibrium_tolerance_mm),pathConstraintEnabled=path_enabled,pathConstraintSides=len(anchors),pathActiveCellIds=sorted(active),pathSampleTimes=list(path_times) if path_enabled else [])
    if len(conflict):
        return result(False,'immutable-fixed-volume-conflict')
    multipliers=np.zeros((2,len(solid.tets)))
    stretch=StretchBand(solid,stretch_strength,weight_scale=stretch_weight_scale)
    for i in range(outer_steps):
        rho=rhos[min(i,len(rhos)-1)]
        if trace:
            print('V077_BAND_STAGE_START '+json.dumps(dict(index=i+1,rho=rho,pathCells=len(active))),flush=True)
        band=VolumeBand(solid,rho,multipliers=multipliers)
        potentials=[band,stretch]
        path_bands=[]
        if path_enabled and active:
            cells=sorted(active)
            for side,ref in enumerate(anchors):
                for t in path_times:
                    p=np.array([path_state[side,t].get(cell,np.zeros(2)) for cell in cells]).T
                    pb=InterpolatedVolumeBand(solid,ref,cells,t,rho,p)
                    if not np.isfinite(pb.evaluate(x,False)[0]):
                        return result(False,'nonpositive-path-sample-initial')
                    path_bands.append((side,pb))
            potentials.extend(pb for _,pb in path_bands)
        if contact is not None:
            from actual_bone_contact import ActualDistancePotential,FixedContactConflict
            bone=ActualDistancePotential(contact,len(x),target,penalty)
            potentials.append(bone)
        try:
            trial,info=minimize(AugmentedSolid(solid,potentials),x,
                                bulk=bulk,iterations=iterations,tolerance_mm=equilibrium_tolerance_mm)
        except Exception as error:
            if contact is None or not isinstance(error,FixedContactConflict):raise
            rows.append({'fixedContactConflict':error.detail})
            return result(False,'fixed-contact-conflict')
        if not np.array_equal(trial[solid.fixed],pins):
            raise RuntimeError('Fixed attachment changed')
        pp=band.update(trial)
        _,g,_=solid.evaluate(trial,bulk)
        _,A=log_volume_jacobian(solid,trial,band.cells)
        g+=(A.T@(band.weights*(pp[1]-pp[0]))).reshape(trial.shape)
        g+=stretch.evaluate(trial)[1]
        for side,pb in path_bands:
            g+=pb.updated_gradient(trial)
            values=pb.update(trial)
            path_state[side,pb.t].update({int(cell):values[:,j].copy() for j,cell in enumerate(pb.cells)})
        depth=None
        if contact is not None:
            g+=bone.evaluate(trial)[1]
            depth=max(r['maxDepthIncreaseMm'] for r in bone.state(trial)[1])
        residual=float(np.linalg.norm(solid.factor.solve(g[solid.free]),axis=1).max(initial=0))
        row=dict(iteration=i+1,rho=rho,residualMm=residual,
                 innerConverged=bool(info['converged']),innerReason=info['reason'],innerIterationsTaken=info['iterations'],maxDepthIncreaseMm=depth,contactPenalty=penalty,**metrics(solid,trial))
        rows.append(row)
        if trace:
            print('V077_BAND_STAGE_DONE '+json.dumps(row),flush=True)
        if not info['converged'] or not np.isfinite(residual) or residual>=equilibrium_tolerance_mm:
            return result(False,'equilibrium-failed')
        x=trial
        multipliers=pp
        if row['outsideVolumeCount']==0 and (depth is None or depth<=.1):
            if not path_enabled:
                return result(True,'discrete-volume-and-vertex-contact-guard' if contact is not None else 'discrete-local-volume-guard')
            b=x.astype(np.float32).astype(float)
            fx=solid.edges(x)@solid.inverse
            fx32=solid.edges(b)@solid.inverse
            checks=[]
            for ref in anchors:
                a=ref.astype(np.float32).astype(float)
                checks.append((certify(solid.edges(ref)@solid.inverse,fx),
                               certify(solid.edges(a)@solid.inverse,fx32)))
            row['continuousJ'],row['storedContinuousJ']=checks[0]
            if len(checks)==2:
                row['destinationContinuousJ'],row['destinationStoredContinuousJ']=checks[1]
            row['pathActiveCellCount']=len(active)
            if all(j['allElementsWithinGuard'] for sides in checks for j in sides):
                return result(True,'path-volume-and-endpoint-guard')
            for sides in checks:
                for j in sides:active.update(j['unresolvedIds'])
            row['nextPathActiveCellCount']=len(active)

        if depth is not None and depth>.1:penalty*=10
    return result(False,'schedule-exhausted')
