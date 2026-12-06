"""Try bone-aligned moving waypoints for the static 9 degree trapezius join."""
import hashlib,json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor
from material_pose import boundary_targets
from linear_volume_band import certify, controls, synthetic
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion
synthetic()
root=Path('test-results')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(folder,index,degree,digest):
    folder=root/folder
    row,=[a for a in json.loads((folder/'report.json').read_text())['rows'] if a['index']==index]
    p=folder/row['file']
    assert p.parent==folder and row['passed'] and row['elev']==degree and sha(p)==row['sha256']==digest
    with np.load(p,allow_pickle=False) as z:
        assert int(z['index'])==index
        return {k:z[k] for k in ('rest','faces','fixed','tets','nodes','center','classes')}
a=read('seed',92,8.625,'b586ba0e1286a0c5c74202568d1800c50c56c9c6920e4a9066f870a714ca5827')
b=read('seed',96,9,'b88fdbe455e59d5b90c4de1137120b899033cd6d720ca977e5ea2f2203f1a2b3')
c=read('forward',1,9.1875,'fb39e2fe946c0b1fbd20b626126515e2c5deb23649edea48990dbed6737e5e88')
for x in (a,c):
    for k in b.keys()-{'nodes'}:assert np.array_equal(b[k],x[k]),k
p=root/'static'/'static9.npz'
rep=json.loads(p.with_suffix('.json').read_text())
assert rep['converged'] and not rep['productAccepted'] and rep['start']=='return'
with np.load(p,allow_pickle=False) as z: s=z['nodes']
rest,t,faces,fixed=(b[k] for k in ('rest','tets','faces','fixed'))
n=int(faces.max()+1);assert n==23187 and len(t)==80265
np.testing.assert_allclose(np.linalg.norm(s[:n]-b['nodes'][:n],axis=1).max(),rep['maxOriginalDeltaMm'],atol=1e-12,rtol=0)
g=json.loads((root/'moving-targets.json').read_text())
assert [q['elev'] for q in g['poses']]==[8.625,8.8125,9,9.09375,9.1875]
original=json.loads((root/'forward'/'targets.json').read_text())['poses']
for i,j in ((2,0),(4,1)):
    assert {k:v for k,v in g['poses'][i].items() if k!='index'}=={k:v for k,v in original[j].items() if k!='index'}
pose={v['elev']:v for v in g['poses']}
scale=g['scale']
pilot=np.load(root/'pilot/reference/cage.npz',allow_pickle=False)
assert np.array_equal(pilot['nodes'],rest) and scale==float(pilot['worldUnitsPerMm'])
solid=Solid(rest,pilot['tets'],fixed,element_weights=pilot['weights'])
assert np.array_equal(solid.tets,t)
pins=lambda deg:boundary_targets(rest,fixed,b['classes'],pose[deg],b['center'],scale)
for deg,x in ((8.625,a['nodes']),(9,s),(9.1875,c['nodes'])):
    assert np.linalg.norm(x[fixed]-pins(deg),axis=1).max()<1e-9
F=lambda x:solid.edges(x)@solid.inverse
store=lambda x:x.astype(np.float32).astype(float)
out={}
for label,left,middle,right,A,B in (('into9',8.625,8.8125,9,a['nodes'],s),
                                     ('out9',9,9.09375,9.1875,s,c['nodes'])):
    assert certify(F(A),F(B))['unresolvedIds']==[34375]
    M,predictor=coupled_boundary_predictor(solid,(A+B)*.5,pins(middle),1000.)
    assert np.linalg.norm(M[fixed]-pins(middle),axis=1).max()<1e-9
    fa,fb=F(A),F(B)
    allowed=t[34375]
    free=np.setdiff1d(allowed,fixed)
    affected=np.flatnonzero(np.isin(t,free).any(axis=1))
    # Include any static predictor violations even if this local test cannot affect them.
    M_F=F(M)
    affected=np.union1d(affected,np.flatnonzero((np.linalg.det(M_F)<.95)|(np.linalg.det(M_F)>1.05)))
    def point(d):
        p=M.copy();p[free]+=d.reshape(-1,3);return p
    def constraints(d):
        p=point(d)[t[affected]]
        fm=np.swapaxes(p[:,1:]-p[:,:1],1,2)@solid.inverse[affected]
        w=np.concatenate((controls(fa[affected],fm),controls(fm,fb[affected])),axis=1)
        return np.r_[(w-.9501).ravel(),(1.0499-w).ravel()]
    ans=minimize(lambda x:.5*np.dot(x,x),np.zeros(3*len(free)),jac=lambda x:x,
                 constraints=[dict(type='ineq',fun=constraints)],bounds=[(-.2,.2)]*(3*len(free)),
                 method='SLSQP',options=dict(maxiter=120,ftol=1e-11))
    z=point(ans.x)
    assert np.array_equal(z[fixed],M[fixed])
    rows=[]
    for X,Y in ((A,z),(z,B)):
        U,V=map(store,(X,Y))
        r0=certify(F(X),F(Y));r1=certify(F(U),F(V))
        r=dict(realVolumeUnresolved=r0['unresolvedIds'],storedVolumeUnresolved=r1['unresolvedIds'])
        if not r0['unresolvedCount'] and not r1['unresolvedCount']:
            j=screen_linear_motion(U[:n],V[:n],faces)
            k=audit_shared_motion(U[:n],V[:n],faces)
            r.update(nonadjacentUnresolved=j['unresolvedCount'],sharedUnresolved=sum(g['unresolvedCount'] for g in k['groups']),
                sweptPass=j['allNonadjacentPairsSeparatedByScreen'] and k['allSharedPairsSeparatedBeyondSharedFeature'])
        rows.append(r)
    ok=all(r.get('sweptPass',False) for r in rows)
    r=dict(angles=[left,middle,right],optimizationSucceeded=bool(ans.success),status=str(ans.message),
           analyticMargin=float(constraints(ans.x).min()),maxAdjustmentMm=float(np.linalg.norm(z-M,axis=1).max()),
           predictor=predictor,geometryPassed=ok,intervals=rows)
    out[label]=r
    print('V077_MOVING_WAYPOINT '+json.dumps({label:r},allow_nan=False),flush=True)
    if ok:np.savez_compressed(root/f'moving-{label}.npz',nodes=z)
(root/'moving-waypoints.json').write_text(json.dumps(dict(diagnosticOnly=True,productAccepted=False,
   boneContactChecked=False,equilibriumChecked=False,static9Sha256=sha(p),cases=out),indent=2,allow_nan=False)+'\n')
