import json,numpy as np
from scipy.optimize import linprog
from research.direct_sat_contact_v077 import choose_axis,validate_axis,projection_gap,pair_rows
a=np.array([[0.,0.,0.],[2.,0.,0.],[0.,2.,0.]])
cross=np.array([[.3,.3,-.2],[.3,.3,.2],[1.5,.3,0.]])
coplanar=np.array([[.2,.2,0.],[1.6,.2,0.],[.2,1.6,0.]])
trials=[("cross_free",a,cross,[0]*3,[0]*3,.4,True),("cross_fixed",a,cross,[1]*3,[1]*3,.4,False),
("coplanar_free",a,coplanar,[0]*3,[0]*3,.05,True),("coplanar_a_fixed",a,coplanar,[1]*3,[0]*3,.05,True),
("cross_tight",a,cross,[1]*3,[1,0,1],.00001,False),("already_separated",a,coplanar+[0,0,.1],[1]*3,[1]*3,.01,True)]
rows=[]
for name,x,y,fa,fb,trust,want in trials:
    p=choose_axis(x,y,fa,fb,trust)
    if p is None:
        assert not want,name;rows.append(dict(name=name,axisAvailable=False,passed=True));continue
    fixed=np.repeat(np.r_[fa,fb].astype(bool),3);bounds=[(0,0) if z else (-trust,trust) for z in fixed]
    # The LP is solved without any diagnostic slack. Every endpoint row is
    # checked against the actual output, and the projected gap independently.
    r=linprog(np.zeros(18),A_ub=p["matrix"],b_ub=p["rhs"],bounds=bounds,method="highs")
    assert r.success==want,(name,r.message)
    if r.success:
        d=r.x.reshape(6,3);assert np.array_equal(r.x[fixed],np.zeros(int(fixed.sum())))
        xx=x+d[:3];yy=y+d[3:];ok,gap=validate_axis(xx,yy,p["axis"])
        assert ok and np.max(p["matrix"]@r.x-p["rhs"])<1e-9 and np.max(np.abs(d))<=trust+1e-9
        rows.append(dict(name=name,gapMm=gap,axis=p["axis"].tolist(),initialGapMm=p["initial_gap_mm"],maxCoordinateMoveMm=float(np.max(np.abs(d))),passed=True))
    else:rows.append(dict(name=name,axisAvailable=True,lpFeasible=False,passed=True))
try:choose_axis(np.zeros((3,3)),cross,[0]*3,[0]*3,.1);raise AssertionError("degenerate input accepted")
except ValueError:pass
print("V077_DIRECT_SAT_UNIT "+json.dumps(dict(scope="Synthetic triangle separation constraint unit test; not native anatomy or whole mesh acceptance.",rows=rows,degenerateRejected=True,allPassed=True)))
