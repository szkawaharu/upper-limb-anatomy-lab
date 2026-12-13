"""Batch test angle continuation from the independently audited 52.875° endpoint."""
import hashlib,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, eye, hstack, vstack
from volumetric_reference import Solid
from material_pose import boundary_targets
from linear_volume_band import certify
from linear_swept_separation import screen_linear_motion
from linear_shared_feature import audit_shared_motion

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
grid=items/'wide-rig'/'targets.json'
assert sha(grid)=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
frames={p['elev']:p for p in read(grid)['poses']}
p=items/'certified-anchor'/'45-535-ring-relief-path.npz'
assert sha(p)=='cf244630434876cf4d3190cc0416d677d3c2fc2928f01b8f3294424259c6885d'
with np.load(p,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces)
    idx={float(a):i for i,a in enumerate(z['angles'])}
    assert 52.75 in idx
    src=z['nodes'][idx[52.75]].astype(float)
pins=lambda degree:boundary_targets(rest,fixed,classes,frames[degree],center,scale)
assert np.linalg.norm(src[fixed]-pins(52.75),axis=1).max()<1e-8
prev=src
proof=read(items/'candidate-proof/swept-5275-to-52875.json')
digest='6d1e61b4a192ea7cc6063a49a89a176657c117beae41eb7d66113772317d550b'
assert proof['allAssignedIntervalsPassed'] and proof['endpointArchiveSha256']==digest
assert proof['startShapeArchiveSha256']==sha(p)
q=items/'candidate'/'52.875-continue-unverified.npz'
assert sha(q)==digest
with np.load(q,allow_pickle=False) as a:
    assert a['angles'].tolist()==[52.875] and np.array_equal(a['faces'],faces)
    src=a['nodes'].astype(float)
assert np.array_equal(src[fixed],pins(52.875).astype('f4'))
F=lambda z:solid.edges(z)@solid.inverse
T=solid.tets
row=np.broadcast_to(np.arange(len(T))[:,None,None],(len(T),4,3)).ravel()
col=(3*T[:,:,None]+np.arange(3)).ravel()
temp=items/'wide-increment';temp.mkdir(exist_ok=True)
# Per-element padding is bounded using coordinate spacing rather than the
# optimizer's unrounded result. The true rounded endpoint and cubic sweep
# still govern acceptance.
lo,hi=.95004,1.04996
round32=lambda x:x.astype('f4').astype(float)
def loss(J):
    L=np.maximum(np.maximum(lo-J,J-hi),0.)
    return float(L.max()),float(np.dot(L,L))
def log(z):
    J=np.linalg.det(F(round32(z)))
    J0=np.linalg.det(F(z))
    return dict(outside=int(((J<.95)|(J>1.05)).sum()),
        minJ=float(J.min()),maxJ=float(J.max()),slack=loss(J0)[0],
        maxSurfaceMotionMm=float(np.linalg.norm((z-src)[:n],axis=1).max()))
def grad(z):
    a,b,c=np.moveaxis(solid.edges(z),2,0)
    dv=np.stack([np.cross(b,c),np.cross(c,a),np.cross(a,b)],axis=1)/(6*solid.volumes[:,None,None])
    dv=np.concatenate([-dv.sum(1,keepdims=True),dv],axis=1)
    return coo_matrix((dv.ravel(),(row,col)),shape=(len(T),z.size)).tocsr()
def step(src,target,startF,name,seed):
    free=solid.free
    z=seed.copy()
    J=np.linalg.det(F(z))
    D=grad(z)
    d=np.sin(np.arange(z.size)).reshape(z.shape)*1e-7
    numeric=(np.linalg.det(F(z+d))-J)/1e-7
    np.testing.assert_allclose(numeric,D@(d.ravel()/1e-7),atol=2e-4,rtol=2e-4)
    result=dict(seed=name,before=log(z),stages=[],releaseEligible=False)
    previous_active=np.zeros(len(T),dtype=bool)
    for stage,radius in enumerate((.0035,.002,.001,.0006,.00035,.0002,.00012,.00008)):
        X=F(z); J=np.linalg.det(X)
        D=grad(z)
        # Conservative spacing over ±one trust box; using full spacing rather
        # than half adds margin for the change in the determinant derivative.
        bound=np.abs(z)+radius
        ulp=np.abs(np.spacing(bound.astype('f4'))).astype(float)
        pad=np.maximum(4e-5,1.5*np.asarray(np.abs(D)@ulp.ravel()).ravel())
        lower=.95+pad;upper=1.05-pad
        assert np.all(lower<upper)
        def merit(j):
            v=np.maximum(np.maximum(lower-j,j-upper),0.)
            return float(v.max()),float(np.dot(v,v))
        before=merit(J)
        if stage>=2 and not log(z)['outside']:break
        near=(J<lower+.0006)|(J>upper-.0006)
        core=np.unique(T[near])
        nodes=np.intersect1d(np.unique(T[np.isin(T,core).any(1)]),free)
        if not len(nodes):break
        coords=(3*nodes[:,None]+np.arange(3)).ravel()
        D=D[:,coords]
        reach=np.asarray(np.abs(D).sum(1)).ravel()*radius
        # Refuse to skip any element that can enter a guard in this box.
        active=near|previous_active|(J-reach<lower)|(J+reach>upper)
        previous_active|=near
        E=D[active]; m=E.shape[0]
        slack=csr_matrix(-np.ones((m,1)))
        mstep=len(coords)
        I=eye(mstep,format='csr')
        rat=csr_matrix(-np.ones((mstep,1)))
        zero_m=csr_matrix((m,1))
        zero_c=csr_matrix((mstep,1))
        # Minimize uniform step norm after feasibility. This avoids arbitrary box-corner moves
        # in the large nullspace that destroy accuracy of the first-order model.
        C=vstack([hstack([E,slack,zero_m]),hstack([-E,slack,zero_m]),
                  hstack([I,zero_c,rat]),hstack([-I,zero_c,rat])],format='csr')
        rhs=np.r_[upper[active]-J[active],J[active]-lower[active],np.zeros(2*mstep)]
        seen=z[nodes]-seed[nodes]
        limits=list(zip(np.maximum(-radius,-.04-seen).ravel(),np.minimum(radius,.04-seen).ravel()))
        opt=linprog(np.r_[np.zeros(mstep),25.,1.],A_ub=C,b_ub=rhs,
            bounds=limits+[(0,None),(0,radius)],method='highs-ipm',options={'time_limit':65})
        record=dict(stage=stage,maxRoundPad=float(pad.max()),nodes=len(nodes),constraints=int(active.sum()),status=int(opt.status))
        result['stages'].append(record)
        if not opt.success:
            print('SWEEP_AWARE_STATUS '+json.dumps(dict(seed=name,**record)),flush=True)
            continue
        record['linearSlack']=float(opt.x[-2])
        record['stepBoxMm']=float(opt.x[-1])
        alternatives=[]
        for step in (1.,.5,.25,.125):
            q=z.copy();q[nodes]+=step*opt.x[:-2].reshape(-1,3)
            JJ=np.linalg.det(F(q))
            if (JJ>0).all():
                alternatives.append((merit(JJ),step,q))
        if not alternatives:continue
        after,step,q=min(alternatives,key=lambda item:item[0])
        if after<before:
            z=q
            record.update(log(z))
        print('SWEEP_AWARE_STATUS '+json.dumps(dict(seed=name,**record),allow_nan=False),flush=True)
    def advance_through_frame(z):
        steps=[]
        seen=set()
        for rep in range(9):
            cert=certify(startF,F(round32(z)))
            ids=np.array(cert['unresolvedIds'],int)
            if not len(ids) or len(ids)>64:break
            seen.update(ids.tolist())
            # Include the one-ring free vertices and all touched cells: individual
            # tetrahedron repair can move the neighboring minimum instead of removing it.
            core=np.unique(T[np.array(sorted(seen),int)])
            first=np.flatnonzero(np.isin(T,core).any(1))
            support=np.intersect1d(np.unique(T[first]),solid.free)
            involved=np.flatnonzero(np.isin(T,support).any(1))
            coords=(3*support[:,None]+np.arange(3)).ravel()
            size=len(coords)
            # Endpoint constraints include every cell influenced by the edit.
            endpoint=F(z)
            Js=np.linalg.det(endpoint)
            dist=np.minimum(Js[involved]-.95,1.05-Js[involved])
            pad=np.clip(.5*dist,4e-6,4e-5)
            X=grad(z)[involved][:,coords]
            lower=[.95+pad-Js[involved]]
            upper=[1.05-pad-Js[involved]]
            g=[X]
            roundedF=F(round32(z))
            # Keep earlier targeted extrema and add nearby cells whose cubic
            # midrange samples sit close to a guard before this adjustment.
            tcheck=np.array([.25,.375,.5,.625,.75])
            fn=startF[involved];gn=roundedF[involved]
            test=np.linalg.det(fn[None]+tcheck[:,None,None,None]*(gn-fn)[None])
            near=(np.min(test,axis=0)<.950035)|(np.max(test,axis=0)>1.049965)
            mids=np.unique(np.r_[np.asarray(sorted(seen),int),involved[near]])
            A=startF[mids]; B=roundedF[mids]
            Q=endpoint[mids]
            event=[]
            probes=np.linspace(0,1,257)
            for j,i in enumerate(mids):
                vals=np.linalg.det((1.-probes[:,None,None])*A[j]+probes[:,None,None]*B[j])
                violations=np.maximum(.95-vals,vals-1.05)
                k=int(np.argmax(violations))
                # For an unresolved narrow extremum, add both immediate neighbors.
                if i in seen:
                    event.append([int(i),float(probes[k]),float(vals[k])])
                t=float(np.clip(probes[k],.0625,.9375))
                mid=(1.-t)*round32(src[T[i]])+t*z[T[i]]
                d,e,f=mid[1:]-mid[0]
                V=np.stack([np.cross(e,f),np.cross(f,d),np.cross(d,e)])/(6*solid.volumes[i])
                D=t*np.vstack([-V.sum(0),V])
                ids_axis=(3*T[i,:,None]+np.arange(3)).ravel()
                kcol=np.searchsorted(coords,ids_axis)
                present=(kcol<len(coords))&(coords[np.minimum(kcol,len(coords)-1)]==ids_axis)
                u=csr_matrix((D.ravel()[present],(np.zeros(present.sum(),int),kcol[present])),shape=(1,size))
                v=float(np.linalg.det((1.-t)*A[j]+t*Q[j]))
                pad=1e-5 if i in seen else 1e-7
                g.append(u)
                lower.append(np.array([.95+pad-v]))
                upper.append(np.array([1.05-pad-v]))
            G=vstack(g,format='csr')
            col=csr_matrix(-np.ones((G.shape[0],1)))
            E=eye(size,format='csr')
            zero=csr_matrix((G.shape[0],1)); zs=csr_matrix((size,1))
            radius=csr_matrix(-np.ones((size,1)))
            C=vstack([hstack([G,col,zero]),hstack([-G,col,zero]),
                       hstack([E,zs,radius]),hstack([-E,zs,radius])],format='csr')
            rhs=np.r_[np.concatenate(upper),-np.concatenate(lower),np.zeros(2*size)]
            ret=linprog(np.r_[np.zeros(size),100.,1.],A_ub=C,b_ub=rhs,
                        bounds=[(-.001,.001)]*size+[(0,None),(0,.001)],method='highs',
                        options={'time_limit':45})
            record=dict(iteration=rep,before=len(ids),events=event,solverStatus=int(ret.status))
            steps.append(record)
            if not ret.success:break
            candidates=[]
            for f in (1.,.75,.5,.25):
                q=z.copy();q[support]+=f*ret.x[:-2].reshape(-1,3)
                Y=F(round32(q))
                j=np.linalg.det(Y)
                if ((j<.95)|(j>1.05)).any():continue
                ck=certify(startF,Y)
                if ck['unresolvedCount']<len(ids):
                    candidates.append((ck['unresolvedCount'],f,q))
            if not candidates:break
            rest_count,f,z=min(candidates,key=lambda x:(x[0],x[1]))
            record.update(after=int(rest_count),fraction=f)
        return z,steps
    if not log(z)['outside']:
        z,steps=advance_through_frame(z)
        result['sweptRepairs']=steps
    assert np.array_equal(z[fixed],target)
    result['after']=log(z)
    result['maxCorrectionFromSeedMm']=float(np.linalg.norm(z-seed,axis=1).max())
    if not result['after']['outside']:
        band=certify(startF,F(round32(z)))
        result['sweptVolumeUnresolved']=band['unresolvedCount']
        if not band['unresolvedCount']:
            a,b=round32(src[:n]),round32(z[:n])
            d=screen_linear_motion(a,b,faces)
            h=audit_shared_motion(a,b,faces)
            result['surfaceNonAdjacentUnresolved']=d['unresolvedCount']
            result['surfaceSharedUnresolved']=sum(y['unresolvedCount'] for y in h['groups'])
            if d['allNonadjacentPairsSeparatedByScreen'] and h['allSharedPairsSeparatedBeyondSharedFeature']:
                return z,result
    return None,result

out=[]
knots=[round32(src).astype('f4')]
degrees=[52.875]
archive=temp/'batch-volume-and-surface-only.npz'
for degree in (53,53.125,53.25,53.375,53.5,53.625):
    target=pins(degree)
    startF=F(round32(src))
    assert np.all(np.isfinite(startF))
    for gain in (1.,.55):
        warm=src+gain*(src-prev)
        seed=solid.predict_boundary(warm,target)
        z,result=step(src,target,startF,'velocity-'+str(gain),seed)
        result.update(degree=degree,acceptedForDiagnostic=z is not None)
        print('WIDE_INCREMENT '+json.dumps(result,allow_nan=False),flush=True)
        out.append(result)
        if z is not None:
            prev,src=src,z
            degrees.append(degree)
            knots.append(round32(src).astype('f4'))
            np.savez_compressed(archive,nodes=np.stack(knots),angles=degrees,faces=faces)
            break
    (temp/'trial.json').write_text(json.dumps(dict(rows=out,angles=degrees,releaseEligible=False,
        archiveSha=sha(archive) if archive.exists() else None),allow_nan=False,indent=2)+'\n')
    if degrees[-1]!=degree:break
