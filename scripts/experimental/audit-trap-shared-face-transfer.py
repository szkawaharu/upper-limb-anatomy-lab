"""Test whether shared internal degrees of freedom can transfer local volume."""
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




area=items/'shared-face-test';area.mkdir(exist_ok=True)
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
# Conform only across a shared interior face. All other faces stay whole.
# Body-centroid-only splits cannot transfer volume across parent tets; introducing
# a common face point provides that degree of freedom without moving the skin.
from itertools import combinations
T=solid.tets
F=np.sort(np.concatenate([T[:,g] for g in combinations(range(4),3)],axis=0),axis=1)
owner=np.tile(np.arange(len(T)),4)
face,ix,count=np.unique(F,axis=0,return_inverse=True,return_counts=True)
assert count.max()==2
assert np.array_equal(face[count==1],np.unique(np.sort(faces,axis=1),axis=0))
order=np.argsort(ix,kind='stable'); first=np.r_[0,np.cumsum(count)[:-1]]
face_id=np.flatnonzero(count==2)
parents=np.c_[owner[order[first[face_id]]],owner[order[first[face_id]+1]]]
dest=boundary_targets(rest,fixed,classes,frames[90],center,scale)
raw=solid.predict_boundary(base,dest)
assert np.array_equal(raw[fixed],dest)
Jraw=np.linalg.det(solid.edges(raw)@solid.inverse)
weights=solid.volumes[parents]
pooled=(weights*Jraw[parents]).sum(1)/weights.sum(1)
eligible=(pooled>=.9501)&(pooled<=1.0499)
selected=set(); rows=[]; counts={True:0,False:0}
def edges(p,t):
    z=p[t]
    return np.stack([z[:,j]-z[:,0] for j in (1,2,3)],axis=2)
def determinant(p,t):
    return np.linalg.det(edges(p,t))
for ii in np.argsort(-abs(np.diff(Jraw[parents],axis=1)[:,0]),kind='stable'):
    ia,ib=parents[ii]
    possible=bool(eligible[ii])
    if counts[possible]>=12: continue
    if ia in selected or ib in selected or not (min(Jraw[ia],Jraw[ib])<.95 and max(Jraw[ia],Jraw[ib])>1.05):
        continue
    ids=np.unique(T[[ia,ib]])
    sh=np.searchsorted(ids,face[face_id[ii]])
    old=np.searchsorted(ids,T[[ia,ib]])
    assert len(ids)==5 and len(sh)==3
    # Local indexing: five pre-existing vertices, two cell centers, one face center.
    kids=[]
    for j,t in enumerate(old):
        for f in combinations(t,3):
            if set(f)==set(sh):
                kids.extend([[5+j,7,a,b] for a,b in combinations(f,2)])
            else:
                kids.append([5+j,*f])
    kids=np.array(kids)
    assert kids.shape==(12,4)
    def lift(p):
        x=p[ids]
        return np.vstack([x,x[old].mean(1),x[sh].mean(0)])
    A=lift(rest); B=lift(base); X=lift(raw)
    sign=determinant(A,kids)<0
    kids[sign]=kids[sign][:,[0,1,3,2]]
    den=determinant(A,kids)
    assert (den>0).all()
    np.testing.assert_allclose(den.reshape(2,6).sum(1),determinant(A,old),rtol=1e-10)
    def vol(x): return determinant(x,kids)/den
    j45=vol(B)
    j45round=vol(B.astype('f4').astype(float))
    expected=np.repeat(determinant(B,old)/determinant(A,old),6)
    np.testing.assert_allclose(j45,expected,atol=1e-9,rtol=1e-9)
    assert np.array_equal(X[:5],raw[ids])
    lo,hi=.9501,1.0499
    def loss(j): return max(float(np.max(lo-j)),float(np.max(j-hi)),0.)
    def rounded(x): return vol(x.astype('f4').astype(float))
    before=rounded(X)
    Y=X.copy()
    step=.02
    for rep in range(12):
        V=vol(Y)
        D=[]
        for i in range(9):
            d=np.zeros((3,3));d.flat[i]=1e-5
            q=Y.copy();q[5:]+=d
            D.append((vol(q)-V)/1e-5)
        D=np.array(D).T
        A_lp=np.column_stack([np.r_[D,-D],-np.ones(24)])
        ans=linprog(np.r_[np.zeros(9),1.],A_ub=A_lp,b_ub=np.r_[hi-V,V-lo],
                    bounds=[(-step,step)]*9+[(0,None)],method='highs')
        if not ans.success: break
        q=Y.copy();q[5:]+=ans.x[:9].reshape(3,3)
        if (vol(q)>0).all() and loss(vol(q))<loss(V)-1e-9:
            Y=q
        else:
            step*=.5
    after=rounded(Y)
    def measure(j):
        return dict(min=float(j.min()),max=float(j.max()),outside=int(((j<.95)|(j>1.05)).sum()),
                    outsideVolumeFraction=float(den[(j<.95)|(j>1.05)].sum()/den.sum()),loss=loss(j))
    selected.update([ia,ib]); counts[possible]+=1
    row=dict(parentCells=[int(ia),int(ib)],old90=Jraw[[ia,ib]].tolist(),pooled90=float(pooled[ii]),possibleInPrinciple=possible,
        at45=measure(j45round),before90=measure(before),after90=measure(after),
        maxInternalChangeMm=float(np.linalg.norm(Y[5:]-X[5:],axis=1).max()),releaseEligible=False)
    assert np.array_equal(Y[:5],X[:5])
    rows.append(row)
    print('SHARED_FACE_PAIR '+json.dumps(row,allow_nan=False),flush=True)
    if len(selected)==48:break
assert rows,'No opposing violations available'
out=dict(rows=rows,pass45=sum(not q['at45']['outside'] for q in rows),count=len(rows),
    improved90=sum(q['after90']['loss']+1e-6<q['before90']['loss'] for q in rows),
    both90=sum(not q['after90']['outside'] for q in rows),releaseEligible=False)
print('SHARED_FACE_TOTAL '+json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True)
(area/'paired.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
