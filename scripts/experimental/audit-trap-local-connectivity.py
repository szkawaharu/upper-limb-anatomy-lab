"""Screen local 2-to-3 reconnections against unchanged physical positions."""
import hashlib, json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from volumetric_reference import Solid
from material_pose import boundary_targets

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
root=items/'wide-rig'
gridfile=root/'targets.json'
grid_sha=sha(gridfile)
assert grid_sha=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
grid=read(gridfile); ps=grid['poses'][:89]
assert grid['worldUnitsPerMm']==scale and [q['elev'] for q in ps]==[45+i/8 for i in range(89)]
reserve={}
for key,label in [('b','clavicle'),('scapula','scapula')]:
    a=read(root/f'rig-bound-{label}.json')
    assert a['bone']==label and a['gridSha256']==grid_sha
    assert all(a['poses'][str(i)]==pose[key] for i,pose in enumerate(ps))
    reserve[key]=[round(float(np.ceil(z['pointBoundMm']*1000)/1000),3) for z in a['rows'][:88]]
    assert len(reserve[key])==88 and max(reserve[key])<=.001




area=items/'local-connectivity';area.mkdir(exist_ok=True)
src=items/'previous'/'45-56-isochoric-strain.npz'
proof=read(src.parent/'wide-study.json')
assert proof['file']==src.name and proof['gridSha256']==grid_sha and sha(src)==proof['sha256']
with np.load(src,allow_pickle=False) as z:
    assert z['angles'][0]==45 and np.array_equal(z['faces'],faces)
    base=z['nodes'][0].astype(float)
wide=items/'wide-ninety'/'targets.json'
assert sha(wide)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
frames={p['elev']:p for p in read(wide)['poses']}
assert all(frames[45][k]==ps[0][k] for k in ('a','b','scapula'))
pin0=boundary_targets(rest,fixed,classes,frames[45],center,scale)
assert np.linalg.norm(base[fixed]-pin0,axis=1).max()<1e-8
from itertools import combinations
T=solid.tets
F=np.sort(np.concatenate([T[:,g] for g in combinations(range(4),3)],axis=0),axis=1)
owner=np.tile(np.arange(len(T)),4)
face,ix,count=np.unique(F,axis=0,return_inverse=True,return_counts=True)
assert count.max()==2
assert np.array_equal(face[count==1],np.unique(np.sort(faces,axis=1),axis=0))
order=np.argsort(ix,kind='stable')
starts=np.r_[0,np.cumsum(count)[:-1]][count==2]
S=face[count==2]; P=np.c_[owner[order[starts]],owner[order[starts+1]]]
A=[]
for j in (0,1):
    N=T[P[:,j]]
    missing=(N[:,:,None]!=S[:,None,:]).all(2)
    assert (missing.sum(1)==1).all()
    A.append(N[missing])
edge=np.sort(np.stack(A,axis=1),axis=1)
encode=lambda pair:pair[:,0]*np.int64(len(rest))+pair[:,1]
current=np.sort(np.concatenate([T[:,g] for g in combinations(range(4),2)],axis=0),axis=1)
edge_id=encode(edge)
fresh=~np.isin(edge_id,encode(current))
N=np.stack([np.column_stack([edge,S[:,i],S[:,j]]) for i,j in ((0,1),(1,2),(2,0))],axis=1)
def det(p,t):
    z=p[t]
    return np.linalg.det((z[...,1:,:]-z[...,:1,:]).swapaxes(-1,-2))
# The oriented signs must come from the old pair's shared-face side:
# if the segment misses the shared triangle, the unsigned volume sum
# exceeds the old bipyramid. This screen excludes degenerate reconnections.
D=det(rest,N)
vol=np.abs(D)
old=(solid.volumes[P]*6).sum(1)
assert np.all(old>0)
good=fresh & (vol.min(1)>1e-12) & (np.abs(vol.sum(1)-old)<np.maximum(1e-12,old*1e-10))
# Verify the alternative boundary as a separate combinatorial check for every
# proposed selected pair. An interior edge that already exists is forbidden.
def bdry(t):
    ff=np.concatenate([np.sort(t[:,list(g)],axis=1) for g in combinations(range(4),3)])
    a,c=np.unique(ff,axis=0,return_counts=True)
    return a[c==1]
idx=np.flatnonzero(good)
assert len(idx)
Pi=P[idx]; Ni=N[idx]; Di=D[idx]
assert len(np.unique(T))>0
use_angles=(45,47.5,52.5,60,75,90)
rows=[]
strict=np.ones(len(idx),bool)
for degree in use_angles:
    z=base if degree==45 else solid.predict_boundary(base,boundary_targets(rest,fixed,classes,frames[degree],center,scale))
    pins=boundary_targets(rest,fixed,classes,frames[degree],center,scale)
    assert np.linalg.norm(z[fixed]-pins,axis=1).max()<1e-8
    z=z.astype('f4').astype(float)
    oldJ=np.linalg.det(solid.edges(z)@solid.inverse)[Pi]
    newJ=det(z,Ni)/Di
    valid=np.all(newJ>0,axis=1)
    v=np.abs(Di)
    agreement=np.abs((newJ*v).sum(1)-(oldJ*solid.volumes[Pi]*6).sum(1))
    assert np.all(agreement<1e-9*np.maximum(1.,v.sum(1)))
    inband=np.all((newJ>=.95)&(newJ<=1.05),axis=1)
    strict&=inband
    was=np.all((oldJ>=.95)&(oldJ<=1.05),axis=1)
    row=dict(degree=degree,positive=int(valid.sum()),inBand=int(inband.sum()),
             converting=int((inband&~was).sum()),stillStrictAllSamples=int(strict.sum()),releaseEligible=False)
    rows.append(row); print('RECONNECT_SCREEN '+json.dumps(row),flush=True)
    if degree==45:
        safe45=inband.copy()
    if degree==90:
        proposal=np.flatnonzero(safe45&inband&~was)
        proposed=list(sorted(proposal,key=lambda i:-float(np.max(np.abs(oldJ[i]-1)))))
        selected=[]; used=set(); used_edges=set()
        for i in proposed:
            p=Pi[i]; e=int(edge_id[idx[i]])
            if used.intersection(p) or e in used_edges: continue
            assert np.array_equal(bdry(T[p]),bdry(Ni[i]))
            used.update(p);used_edges.add(e)
            selected.append(dict(parents=p.tolist(),old90=oldJ[i].tolist(),new90=newJ[i].tolist(),
                                 boundaryUnchanged=True))
summary=dict(candidateFresh=int(fresh.sum()),restBoundaryAndVolume=len(idx),pass45=int(safe45.sum()),
             endpointConversions=len(proposal),disjointEndpointConversions=len(selected),
             allSixRawSamples=int(strict.sum()),releaseEligible=False)
print('RECONNECT_TOTAL '+json.dumps(summary),flush=True)
(area/'screen.json').write_text(json.dumps(dict(summary=summary,rows=rows,selected=selected),allow_nan=False,indent=2)+'\n')
