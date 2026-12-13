"""Rebalance the 53.25–53.4375 window, not a smaller angle step."""
import hashlib,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, eye, hstack, vstack
from volumetric_reference import Solid
from material_pose import boundary_targets
from linear_volume_band import certify,controls
from linear_swept_separation import screen_linear_motion,axes_at,oriented_gaps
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
fine=items/'fine-rig'/'targets.json'
frames={p['elev']:p for p in read(fine)['poses']}
assert all({k:v for k,v in f.items() if k!='index'}=={k:v for k,v in frames[f['elev']].items() if k!='index'}
           for f in read(grid)['poses'])
assert [d for d in frames if 53.25<=d<=54]==[53.25+i/16 for i in range(13)]
pins=lambda degree:boundary_targets(rest,fixed,classes,frames[degree],center,scale)
p=items/'batch'/'batch-volume-and-surface-only.npz'
q=items/'lattice'/'53.25-volume-surface-only.npz'
proof=read(items/'seam-proof'/'swept-53125-to-5325.json')
assert proof['allAssignedIntervalsPassed'] and proof['startShapeArchiveSha256']==sha(p)
assert proof['endpointArchiveSha256']==sha(q)=='db7da1977e5e902fa314dc7434c62204cc40a7862bf8f78090e8e439063f00bc'
with np.load(p,allow_pickle=False) as a,np.load(q,allow_pickle=False) as b:
    assert a['angles'][-1]==53.125 and b['angles'].tolist()==[53.25]
    assert np.array_equal(a['faces'],faces) and np.array_equal(b['faces'],faces)
    prev=a['nodes'][-1].astype(float)
    src=b['nodes'].astype(float)
assert np.array_equal(src[fixed],pins(53.25).astype('f4'))
F=lambda z:solid.edges(z)@solid.inverse
T=solid.tets
gradient_rows=np.broadcast_to(np.arange(len(T))[:,None,None],(len(T),4,3)).ravel()
gradient_columns=(3*T[:,:,None]+np.arange(3)).ravel()
temp=items/'fine-batch';temp.mkdir(exist_ok=True)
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
    return coo_matrix((dv.ravel(),(gradient_rows,gradient_columns)),shape=(len(T),z.size)).tocsr()
def cubic_repair(z0,direction,minGap,A,B,P,start):
    x=round32(z0)
    progress=[]
    seen=set()
    geom=np.zeros((9,x.size))
    for i,(u,v) in enumerate((u,v) for u in A for v in B):
        geom[i,3*v:3*v+3]=direction
        geom[i,3*u:3*u+3]=-direction
    for attempt in range(6):
        finish=F(round32(x))
        audit=certify(start,finish)
        ids=audit['unresolvedIds']
        if not ids:break
        seen.update(ids)
        free=np.intersect1d(np.unique(T[np.array(sorted(seen),int)]),solid.free)
        ss=np.intersect1d(solid.free,np.unique(T[np.isin(T,free).any(1)]))
        if not len(ss):break
        inc=np.flatnonzero(np.isin(T,ss).any(1))
        cidx=(3*ss[:,None]+np.arange(3)).ravel()
        rows=[csr_matrix(geom[:,cidx])]
        lower=[np.full(9,minGap)-geom@x.ravel()]
        upper=[np.full(9,np.inf)]
        times=(.125,.25,.375,.5,.625,.75,.875,1.)
        for t in times:
            mp=(1-t)*P+t*x
            J=np.linalg.det(F(mp))[inc]
            pad=np.clip(.25*np.minimum(J-.95,1.05-J),5e-7,1e-5)
            rows.append(grad(mp)[inc][:,cidx]*t)
            lower.append(.95+pad-J)
            upper.append(1.05-pad-J)
        events=[]
        for i in sorted(seen):
            b0,b1,b2,b3=controls(start[[i]],finish[[i]])[0]
            co=np.array([b0,3*(b1-b0),3*(b2-2*b1+b0),b3-3*b2+3*b1-b0])
            tt=np.polynomial.polynomial.polyroots(np.array([co[1],2*co[2],3*co[3]]))
            tt=np.r_[1.,tt.real[(np.abs(tt.imag)<1e-12)&(tt.real>1e-5)&(tt.real<1.)]]
            for t in tt:
                j=float(np.polynomial.polynomial.polyval(t,co))
                if min(j-.95,1.05-j)>3e-5:continue
                mp=(1-t)*P+t*x
                ds=grad(mp)[i][:,cidx]*t
                # Near-singular cells amplify Float32 position changes.
                # Keep the intended correction well above the lattice error
                # of the actual free coordinates (pins are already rounded).
                lattice=np.abs(np.spacing((np.abs(x.ravel()[cidx])+.001).astype('f4'))).astype(float)
                margin=max(8e-6,1.5*float((abs(ds)@lattice)[0]))
                assert margin<.025
                events.append([i,float(t),j,margin])
                rows.append(ds)
                lower.append(np.array([.95+margin-j]))
                upper.append(np.array([1.05-margin-j]))
        H=vstack(rows,format='csr');ll=np.concatenate(lower);hh=np.concatenate(upper)
        yes=np.isfinite(hh)
        nvar=len(cidx); I=eye(nvar,format='csr')
        c=csr_matrix(-np.ones((H.shape[0],1)));zi=csr_matrix((nvar,1));zm=csr_matrix((H.shape[0],1))
        rad=csr_matrix(-np.ones((nvar,1)))
        M=vstack([hstack([H[yes],c[yes],zm[yes]]),hstack([-H,c,zm]),hstack([I,zi,rad]),hstack([-I,zi,rad])],format='csr')
        opt=linprog(np.r_[np.zeros(nvar),100.,1.],A_ub=M,b_ub=np.r_[hh[yes],-ll,np.zeros(2*nvar)],
             bounds=[(-.001,.001)]*nvar+[(0,None),(0,.001)],method='highs',options={'time_limit':30})
        row=dict(before=len(ids),events=events,status=int(opt.status))
        progress.append(row)
        if not opt.success:break
        for f in (1.,.75,.5):
            X=x.copy();X[ss]+=f*opt.x[:-2].reshape(-1,3)
            Q=round32(X)
            if float(np.min(geom@Q.ravel()))<=1e-6:continue
            check=certify(start,F(Q))
            if check['unresolvedCount']<len(ids):
                x=Q;row['after']=check['unresolvedCount'];break
        if 'after' not in row:break
    assert np.array_equal(x[fixed],round32(z0)[fixed])
    return x,progress

def guard_surface(src,z,distinct,shared,minimum=.0001,wider=False):
    if len(distinct['unresolved'])!=1:return None,[]
    aa,bb=distinct['unresolved'][0]['pair']
    A,B=faces[aa],faces[bb]
    P=round32(src)
    start=F(P)
    x=round32(z)
    ax,valid=axes_at(P[A][None],P[B][None])
    left,right=oriented_gaps(P[A][None],P[B][None],ax)
    gaps=np.r_[left[0],right[0]]
    valid=np.tile(valid[0],2)&(gaps>1e-8)
    if not valid.any():return None,[]
    all_dir=np.r_[ax[0],-ax[0]]
    involved_faces=[aa,bb]+[f for g in shared['groups'] for e in g['unresolved'] for f in e['pair']]
    if len(involved_faces)>36:return None,[]
    core=np.unique(faces[np.array(involved_faces,int)])
    ring=np.unique(T[np.isin(T,core).any(1)])
    if wider:
        for _ in range(2): ring=np.unique(T[np.isin(T,ring).any(1)])
    nodes=np.intersect1d(solid.free,ring)
    local=np.flatnonzero(np.isin(T,nodes).any(1))
    col=(3*nodes[:,None]+np.arange(3)).ravel()
    nn=len(col)
    out=[]
    for ii in [j for j in np.argsort(-gaps) if valid[j]][:2]:
        direct=all_dir[ii]
        sep=np.zeros((9,x.size))
        for k,(a,b) in enumerate((a,b) for a in A for b in B):
            sep[k,3*b:3*b+3]=direct
            sep[k,3*a:3*a+3]=-direct
        want=float(minimum)
        mats=[csr_matrix(sep[:,col])]
        low=[want-sep@x.ravel()]
        high=[np.full(9,np.inf)]
        for t in (np.arange(1,17)/16 if wider else np.arange(1,9)/8):
            m=(1-t)*P+t*x
            Fm=np.linalg.det(F(m))[local]
            D=grad(m)[local][:,col]*t
            pad=np.clip(.25*np.minimum(Fm-.95,1.05-Fm),5e-7,1.5e-5)
            mats.append(D);low.append(.95+pad-Fm);high.append(1.05-pad-Fm)
        M=vstack(mats,format='csr'); ll=np.concatenate(low); hh=np.concatenate(high)
        keep=np.isfinite(hh)
        zc=csr_matrix((len(ll),1)); sc=csr_matrix(-np.ones((len(ll),1)))
        e=eye(nn,format='csr'); ze=csr_matrix((nn,1)); pe=csr_matrix(-np.ones((nn,1)))
        C=vstack([hstack([M[keep],sc[keep],zc[keep]]),hstack([-M,sc,zc]),hstack([e,ze,pe]),hstack([-e,ze,pe])],format='csr')
        v=linprog(np.r_[np.zeros(nn),100.,1.],A_ub=C,b_ub=np.r_[hh[keep],-ll,np.zeros(2*nn)],
            bounds=[(-.008,.008)]*nn+[(0,None),(0,.008)],method='highs',options={'time_limit':30})
        row=dict(pair=[aa,bb],axis=int(ii),status=int(v.status),startingGapMm=float(gaps[ii]),requestedGapMm=want,freeNodes=len(nodes))
        out.append(row)
        if not v.success:continue
        y=x.copy();y[nodes]+=v.x[:-2].reshape(-1,3)
        y,tail=cubic_repair(y,direct,want*.5,A,B,P,start)
        assert np.array_equal(y[fixed],x[fixed])
        J=certify(start,F(y))
        d=screen_linear_motion(P[:n],y[:n],faces)
        h=audit_shared_motion(P[:n],y[:n],faces)
        row.update(tail=tail,achievedGapMm=float((sep@y.ravel()).min()),volume=J['unresolvedCount'],distinct=d['unresolvedCount'],
                   shared=sum(g['unresolvedCount'] for g in h['groups']),
                   maxMovementFromPredictorMm=float(np.linalg.norm(y-x,axis=1).max()))
        if row['volume']==row['distinct']==row['shared']==0 and row['achievedGapMm']>=.99*want:
            return y,out
    return None,out

def step(src,target,startF,name,seed,rejected):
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
            cubic=controls(A,B)
            spacing=np.abs(np.spacing((np.abs(z.ravel()[coords])+.001).astype('f4'))).astype(float)
            probes=np.linspace(0,1,257)
            for j,i in enumerate(mids):
                vals=np.linalg.det((1.-probes[:,None,None])*A[j]+probes[:,None,None]*B[j])
                violations=np.maximum(.95-vals,vals-1.05)
                k=int(np.argmax(violations))
                # For an unresolved narrow extremum, add both immediate neighbors.
                if i in seen:
                    event.append([int(i),float(probes[k]),float(vals[k])])
                t=float(np.clip(probes[k],.0625,.9375))
                if i in seen:
                    a0,a1,a2,a3=cubic[j]
                    coeff=np.array([a0,3*(a1-a0),3*(a2-2*a1+a0),a3-3*a2+3*a1-a0])
                    real=np.polynomial.polynomial.polyroots(np.array([coeff[1],2*coeff[2],3*coeff[3]]))
                    cand=np.r_[0.,1.,real.real[(np.abs(real.imag)<1e-12)&(real.real>0)&(real.real<1)]]
                    jt=np.polynomial.polynomial.polyval(cand,coeff)
                    t=float(cand[np.argmax(np.maximum(.95-jt,jt-1.05))])
                    if t<1e-5:continue
                mid=(1.-t)*round32(src[T[i]])+t*z[T[i]]
                d,e,f=mid[1:]-mid[0]
                V=np.stack([np.cross(e,f),np.cross(f,d),np.cross(d,e)])/(6*solid.volumes[i])
                D=t*np.vstack([-V.sum(0),V])
                ids_axis=(3*T[i,:,None]+np.arange(3)).ravel()
                kcol=np.searchsorted(coords,ids_axis)
                present=(kcol<len(coords))&(coords[np.minimum(kcol,len(coords)-1)]==ids_axis)
                u=csr_matrix((D.ravel()[present],(np.zeros(present.sum(),int),kcol[present])),shape=(1,size))
                v=float(np.linalg.det((1.-t)*A[j]+t*Q[j]))
                pad=max(1e-5,1.5*float((abs(u)@spacing)[0])) if i in seen else 1e-7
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
            repaired,attempts=guard_surface(src,z,d,h)
            result['localSurfaceRepair']=attempts
            result['distinctPairs']=d['unresolved'][:16]
            result['sharedPairs']=[g['unresolved'][:16] for g in h['groups']]
            if repaired is not None:return repaired,result
    rejected.append(round32(z))
    return None,result

prior_pack=items/'fine-batch-pinned'/'fine-batch'/'batch-volume-and-surface-only.npz'
audit=read(items/'fine-proof'/'swept-5325-to-53375.json')
assert audit['allAssignedIntervalsPassed'] and audit['endpointArchiveSha256']==sha(prior_pack)
assert audit['frameGridSha256']==sha(fine) and audit['startShapeArchiveSha256']==sha(q)
with np.load(prior_pack,allow_pickle=False) as z:
    assert z['angles'].tolist()==[53.25,53.3125,53.375] and np.array_equal(z['faces'],faces)
    assert np.array_equal(z['nodes'][0],round32(src))
    frozen=[round32(x) for x in z['nodes']]

# Simultaneously adjust three keys while preserving the exact 53.25 anchor.
# For each interval, assemble determinant derivatives with respect to both
# keys, and refine against exact cubic extrema and Float32 serialization.
pair=[43169,43984]
near_faces=[43169,43984,43171,43983]
A,B=faces[pair]
P=frozen[0]
ax,valid=axes_at(P[A][None],P[B][None])
left,right=oriented_gaps(P[A][None],P[B][None],ax)
a0=np.r_[left[0],right[0]]
possible=np.tile(valid[0],2)&(a0>1e-8)
assert possible.any()
axis=int(np.argmax(np.where(possible,a0,-np.inf)))
direct=np.r_[ax[0],-ax[0]][axis]
sep=np.zeros((9,P.size))
for k,(u,v) in enumerate((u,v) for u in A for v in B):
    sep[k,3*v:3*v+3]=direct
    sep[k,3*u:3*u+3]=-direct
degrees=[53.25,53.3125,53.375,53.4375]
last_deg=degrees[-1]
start=frozen[-1]
warm=start+.55*(start-frozen[-2])
seed=solid.predict_boundary(warm,pins(last_deg))
rejected=[]
endpoint,record=step(start,pins(last_deg),F(start),'end-predictor',seed,rejected)
if endpoint is None:
    endpoint=rejected[0]
keys=[*frozen,round32(endpoint)]
target_gap=np.array([.0002,.00035,.00055],float)
guards={}
for i,p in enumerate(frozen[:-1]):
    assert np.array_equal(p[fixed],pins(degrees[i]).astype('f4'))
def extremes(f0,f1,ids):
    for i,values in zip(ids,controls(f0[ids],f1[ids])):
        a,b,c,d=values
        co=np.array([a,3*(b-a),3*(c-2*b+a),d-3*c+3*b-a])
        roots=np.polynomial.polynomial.polyroots([co[1],2*co[2],3*co[3]])
        tt=roots.real[(np.abs(roots.imag)<1e-12)&(roots.real>1e-6)&(roots.real<1.)]
        main=np.r_[tt,1.]
        for t,j in zip(main,np.polynomial.polynomial.polyval(main,co)):
            if min(j-.95,1.05-j)<4e-5:
                yield int(i),float(t)
def certify_keys(z):
    fs=[F(y) for y in z]
    vol=[certify(x,y) for x,y in zip(fs[:-1],fs[1:])]
    gaps=np.array([float((sep@y.ravel()).min()) for y in z[1:]])
    return fs,vol,gaps
def grade(v,g):
    return (sum(x['unresolvedCount'] for x in v),float(np.maximum(target_gap*.99-g,0).sum()))
trace=[]
root=np.unique(faces[near_faces])
out=temp/'joint-headroom.json'
for it in range(7):
    fs,vol,gaps=certify_keys(keys)
    row=dict(iteration=it,volumes=[v['unresolvedCount'] for v in vol],gapsMm=gaps.tolist())
    trace.append(row)
    print('JOINT_HEADROOM '+json.dumps(row),flush=True)
    out.write_text(json.dumps(dict(trace=trace,fitSeed=record,accepted=False),indent=2)+'\n')
    if not any(v['unresolvedCount'] for v in vol) and np.all(gaps>0):
        surfaces=[] 
        for p,q1 in zip(keys[:-1],keys[1:]):
            aa=screen_linear_motion(p[:n],q1[:n],faces)
            bb=audit_shared_motion(p[:n],q1[:n],faces)
            surfaces.append([aa['unresolvedCount'],sum(g['unresolvedCount'] for g in bb['groups'])])
        row['surfaceFailures']=surfaces
        print('JOINT_SURFACE '+json.dumps(row),flush=True)
        if not any(n for group in surfaces for n in group):
            for i,x in enumerate(keys):
                assert np.array_equal(x[fixed],pins(degrees[i]).astype('f4'))
            archive=temp/'joint-headroom.npz'
            np.savez_compressed(archive,nodes=np.stack(keys).astype('f4'),angles=degrees,faces=faces)
            out.write_text(json.dumps(dict(trace=trace,fitSeed=record,accepted=True,
                releaseEligible=False,archiveSha256=sha(archive),frameGridSha256=sha(fine),
                sourceArchiveSha256=sha(prior_pack),surfaceFailures=surfaces,
                meetsAspirationalHeadroom=bool(np.all(gaps>=target_gap*.99))),indent=2)+'\n')
            print('JOINT_ACCEPT '+sha(archive),flush=True)
            break
    bad=[i for v in vol for i in v['unresolvedIds']]
    if len(bad)>400:
        row['boundedStop']='too many global residuals for local window'
        break
    core=np.unique(np.r_[root,T[bad].ravel() if bad else root])
    for _ in range(2):
        core=np.unique(T[np.isin(T,core).any(1)])
    nodes=np.intersect1d(solid.free,core)
    local=np.flatnonzero(np.isin(T,nodes).any(1))
    coords=(3*nodes[:,None]+np.arange(3)).ravel()
    count=len(coords)
    S=[];LL=[];HH=[]
    lattice=np.maximum.reduce([np.abs(np.spacing((np.abs(x.ravel()[coords])+.001).astype('f4'))).astype(float) for x in keys])
    def add(k,D,amin,amax,t=None):
        W=[csr_matrix((D.shape[0],count)) for _ in range(3)]
        if t is None:
            W[k]=D
        else:
            if k:W[k-1]=D*(1-t)
            W[k]=D*t
        S.append(hstack(W,format='csr'));LL.append(amin);HH.append(amax)
    for k,(p,q1) in enumerate(zip(keys[:-1],keys[1:])):
        add(k,csr_matrix(sep[:,coords]),target_gap[k]-sep@q1.ravel(),np.full(9,np.inf))
        for t in (.125,.25,.375,.5,.625,.75,.875,1.):
            z=(1-t)*p+t*q1
            J=np.linalg.det(F(z))[local]
            D=grad(z)[local][:,coords]
            margin=np.clip(.5*np.minimum(J-.95,1.05-J),8e-7,2e-5)
            add(k,D,.95+margin-J,1.05-margin-J,t)
        for i,t in extremes(fs[k],fs[k+1],vol[k]['unresolvedIds']):
            guards[(k,i,round(t,7))]=t
    for (k,i,_),t in guards.items():
        z=(1-t)*keys[k]+t*keys[k+1]
        j=float(np.linalg.det(F(z)[i]))
        D=grad(z)[i][:,coords]
        if D.nnz==0:continue
        pad=max(1.2e-5,1.35*float((abs(D)@lattice)[0]))
        add(k,D,np.array([.95+pad-j]),np.array([1.05-pad-j]),t)
    M=vstack(S,format='csr'); ll=np.concatenate(LL);hh=np.concatenate(HH);keep=np.isfinite(hh)
    N=3*count
    slack=csr_matrix(-np.ones((M.shape[0],1)));zero=csr_matrix((M.shape[0],1))
    I=eye(N,format='csr');rad=csr_matrix(-np.ones((N,1)));nil=csr_matrix((N,1))
    K=vstack([hstack([M[keep],slack[keep],zero[keep]]),hstack([-M,slack,zero]),hstack([I,nil,rad]),hstack([-I,nil,rad])],format='csr')
    fit=linprog(np.r_[np.zeros(N),1000.,1.],A_ub=K,b_ub=np.r_[hh[keep],-ll,np.zeros(2*N)],
        bounds=[(-.004,.004)]*N+[(0,None),(0,.004)],method='highs',options={'time_limit':90})
    row.update(lp=int(fit.status),freeNodes=len(nodes),constraints=M.shape[0])
    if not fit.success:break
    motions=fit.x[:N].reshape(3,-1,3)
    candidates=[]
    for mix in (1.,.75,.5,.25):
        moving=[q1.copy() for q1 in keys]
        for j in range(3): moving[j+1][nodes]+=mix*motions[j]
        moving=[round32(q1) for q1 in moving]
        _,vv,gg=certify_keys(moving)
        candidates.append((grade(vv,gg),mix,moving))
    best,mix,moving=min(candidates,key=lambda x:x[:2])
    row.update(choice=mix,nextGrade=best)
    if best>=grade(vol,gaps) and it>=2:break
    keys=moving
else:
    row['boundedStop']='iteration limit'
if not read(out)['accepted']:
    out.write_text(json.dumps(dict(trace=trace,fitSeed=record,accepted=False,releaseEligible=False),indent=2)+'\n')
