"""Tiny fixed-end repairs for residual interior-of-interval volume extrema."""
import numpy as np
from linear_volume_band import certify

def repair_sweep_endpoint(solid, previous, candidate, seed, max_moves=.035):
    F=lambda x:solid.edges(x.astype('f4').astype(float))@solid.inverse
    P=F(previous)
    z=candidate.copy()
    repair=[]
    for k in range(4):
        state=certify(P,F(z))
        if state['allElementsWithinGuard']:break
        if len(state['unresolvedIds'])>4:break
        i=state['unresolvedIds'][0]
        tet=solid.tets[i]
        def det(x):
            return float(np.linalg.det((x[1:]-x[:1]).T@solid.inverse[i]))
        samples=[det((1-a)*previous[tet]+a*z[tet]) for a in np.linspace(0,1,33)]
        sign=1 if min(samples)<.95 else -1
        y=z[tet].copy(); j0=det(y)
        best=None
        for q,node in enumerate(tet):
            if node not in solid.free:continue
            grad=[]
            for n in range(3):
                b=y.copy();b[q,n]+=1
                grad.append(det(b)-j0)
            grad=np.array(grad)
            if grad@grad<=1e-20:continue
            for dv in (.00020,.00040,.00080,.00160):
                cand=z.copy()
                cand[node]+=sign*dv*grad/(grad@grad)
                step=float(np.linalg.norm(cand[node]-z[node]))
                shift=float(np.linalg.norm(cand-seed,axis=1).max())
                if step>.002 or shift>max_moves:continue
                test=certify(P,F(cand))
                key=(test['unresolvedCount'],step,int(node))
                if key[0]<state['unresolvedCount'] and (best is None or key<best[0]):
                    best=(key,cand,dv,shift)
                if key[0]==0:break
        if best is None:break
        key,z,gain,shift=best
        repair.append(dict(tet=i,node=key[2],deltaJ=sign*gain,displacementMm=key[1],totalMaxDisplacementMm=shift))
    assert np.array_equal(z[solid.fixed],candidate[solid.fixed])
    return z,repair
