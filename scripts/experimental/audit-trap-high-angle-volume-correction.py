"""Compare bounded surface-preserving volume corrections; diagnostic only."""
import hashlib, json
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
from volumetric_preconditioner import coupled_boundary_predictor, strain_metric_matrix
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from material_pose import boundary_targets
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
folder=items/'seed'
report=read(folder/'report.json')
# The archived run stopped at its bounded substage, not the full grid.
assert report['completed'] is False and report['productAccepted'] is False
assert report['boundedStageCompleted'] is True and report['boundedTargetIndex']==report['lastAcceptedIndex']==4
assert report['lastAcceptedDeg']==15.75 and report['direction']=='forward'
last=report['rows'][-1]
assert last['passed'] is True and last['index']==4 and last['elev']==15.75
seed=folder/last['file']
assert seed.parent==folder and sha(seed)==last['sha256']=='89604f5144e5d609a89fc07f43f3fb8691089059f027462fac0045f933bfe58c'
with np.load(seed,allow_pickle=False) as a:
    for key,value in [('rest',rest),('tets',solid.tets),('faces',faces),('fixed',fixed),('classes',classes),('center',center)]:
        assert np.array_equal(a[key],value),key
    X=a['nodes'].copy()
assert sha(folder/'targets.json')==report['frameGridSha256']=='4133ee34982fb9c342d785675524b7fbb9e20c0300d3b165fa5e418746a79483'
old=read(folder/'targets.json')
base=next(t for t in old['poses'] if t['elev']==15.75)
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert np.linalg.norm(X[fixed]-pins(base),axis=1).max()<1e-9

coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)
poses=read(items/'high-angle-rig.json')
assert [s['angle'] for s in poses]==[0,16,30,45,60,90,0] and poses[0]==poses[-1]
same16=next(t for t in old['poses'] if t['elev']==16)
for k in ('a','b','scapula'):
    for field in ('q','p','rest'):
        np.testing.assert_allclose(poses[1][k][field],same16[k][field],rtol=0,atol=1e-8)

# Preserve the exact rig and attach a volume-only corrector to the
# non-inverting chained predictor. No predicted frame is promoted.
grad=np.concatenate([-solid.inverse.sum(1)[:,None,:],solid.inverse],axis=1)
free=(solid.free[:,None]*3+np.arange(3)).ravel()
ids=solid.tets[:,:,None]*3+np.arange(3)[None,None,:]
ns=len(solid.rest)*3
# Give tiny elements limited but nonzero influence without ignoring them.
w=np.sqrt(.9*solid.weights+.1/len(solid.tets))
lower,upper=np.log([.958,1.042])

def evalj(z):
    return np.linalg.det(solid.edges(z)@solid.inverse)
def error(J):
    value=np.log(J)
    return w*(value-np.clip(value,lower,upper))
def correct(seed,trust):
    z=seed.copy()
    H=strain_metric_matrix(solid,seed,0.).tocsc()
    hist=[]
    for i in range(12):
        F=solid.edges(z)@solid.inverse
        J=np.linalg.det(F)
        r=error(J)
        old=float(r@r)
        if ((J<.95)|(J>1.05)).sum()==0:
            break
        invT=np.linalg.inv(F).transpose(0,2,1)
        data=np.einsum('tij,taj->tai',invT,grad)*w[:,None,None]
        active=(r!=0)
        # Keep light damping for previously healthy elements.
        data[~active]*=.2
        B=coo_matrix((data.ravel(),(np.broadcast_to(np.arange(len(J))[:,None,None],ids.shape).ravel(),
                                     ids.ravel())),shape=(len(J),ns)).tocsr()[:,free]
        A=(B.T@B+0.01*H).tocsc()
        delta=splu(A,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.).solve(-(B.T@r)).reshape(-1,3)
        assert np.isfinite(delta).all()
        cap=min(1.,trust/max(np.linalg.norm(delta,axis=1).max(),1e-30))
        for a in cap*2.**-np.arange(11):
            cand=z.copy()
            cand[solid.free]+=a*delta
            if np.linalg.norm(cand-seed,axis=1).max()>trust:
                continue
            j1=evalj(cand)
            if j1.min()<=1e-9:
                continue
            rr=error(j1)
            score=float(rr@rr)
            if score<old:
                hist.append([i,float(a),old,score])
                z=cand
                break
        else:
            break
    return z,hist

def metrics(z,seed,pose,mode,hist):
    F=solid.edges(z)@solid.inverse
    J=np.linalg.det(F)
    sv=np.linalg.svd(F,compute_uv=False)
    sample=contact.scan(z,pose)[0]
    return dict(angle=pose['elev'],mode=mode,predictOnly=True,minJ=float(J.min()),maxJ=float(J.max()),
                outside=int(((J<.95)|(J>1.05)).sum()),minStretch=float(sv.min()),maxStretch=float(sv.max()),
                maxDisplacement=float(np.linalg.norm(z-seed,axis=1).max()),score=float(error(J)@error(J)),
                contact=sample,history=hist)

rows=[]
prior=X.copy()
for frame in poses[1:-1]:
    angle=frame['angle']
    pose={**frame,'elev':angle,'plane':0}
    target=pins(pose)
    seed,_=coupled_boundary_predictor(solid,prior,target,1000.)
    assert evalj(seed).min()>1e-9 and np.array_equal(seed[fixed],target)
    prior=seed
    if angle not in (16,30,90):
        continue
    trials=[('seed',seed,[])]
    for trust in (.25,1.0):
        z,hist=correct(seed,trust)
        assert np.array_equal(z[fixed],target) and evalj(z).min()>1e-9
        trials.append((f'corrected-{trust}',z,hist))
    for mode,z,hist in trials:
        row=metrics(z,seed,pose,mode,hist)
        file=items/f'volume-{angle}-{mode}.npz'
        np.savez_compressed(file,nodes=z,surface=contact.surface(z),faces=faces)
        row.update(file=file.name,sha256=sha(file))
        print('EDGE_BOUNDED_VOLUME '+json.dumps(row),flush=True)
        rows.append(row)
(items/'high-angle-volume-predictor.json').write_text(json.dumps(rows,indent=2)+'\n')
