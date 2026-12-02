"""Shared offline local-volume band continuation, not a production solver.
No muscle-specific parameters, pin relaxation, cell removal or mesh edits.
Failed candidate returns the original input; diagnostics retain the failure.
Bone and self-contact are separate required gates before any adoption.
"""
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

def solve_band(solid,initial,*,bulk=1000.,iterations=150,outer_steps=12):
    x=initial.copy()
    pins=x[solid.fixed].copy()
    baseline=metrics(solid,x)
    fixed_cells=np.all(np.isin(solid.tets,solid.fixed),axis=1)
    J=np.linalg.det(solid.edges(x)@solid.inverse)
    conflict=np.flatnonzero(fixed_cells&((J<.95)|(J>1.05)))
    rows=[]
    def result(ok,reason):
        return (x.copy() if ok else initial.copy()),dict(
            converged=ok,reason=reason,baseline=baseline,stages=rows,
            fixedConflictCount=len(conflict),fixedConflictIds=conflict.tolist(),
            rolledBack=not ok,productAccepted=False,boneContactEvaluated=False,
            selfCollisionEvaluated=False,volumeGuard=[.95,1.05],
            residualGuardMm=.001)
    if len(conflict):
        return result(False,'immutable-fixed-volume-conflict')
    multipliers=np.zeros((2,len(solid.tets)))
    stretch=StretchBand(solid,100.)
    for i in range(outer_steps):
        rho=(300.,1000.,3000.,10000.)[min(i,3)]
        band=VolumeBand(solid,rho,multipliers=multipliers)
        trial,info=minimize(AugmentedSolid(solid,[band,stretch]),x,
                            bulk=bulk,iterations=iterations,tolerance_mm=.001)
        if not np.array_equal(trial[solid.fixed],pins):
            raise RuntimeError('Fixed attachment changed')
        pp=band.update(trial)
        _,g,_=solid.evaluate(trial,bulk)
        _,A=log_volume_jacobian(solid,trial,band.cells)
        g+=(A.T@(band.weights*(pp[1]-pp[0]))).reshape(trial.shape)
        g+=stretch.evaluate(trial)[1]
        residual=float(np.linalg.norm(solid.factor.solve(g[solid.free]),axis=1).max(initial=0))
        row=dict(iteration=i+1,rho=rho,residualMm=residual,
                 innerConverged=bool(info['converged']),**metrics(solid,trial))
        rows.append(row)
        if not info['converged'] or not np.isfinite(residual) or residual>=.001:
            return result(False,'equilibrium-failed')
        x=trial
        multipliers=pp
        if row['outsideVolumeCount']==0:
            return result(True,'discrete-local-volume-guard')
    return result(False,'schedule-exhausted')
