"""Batch test angle continuation from the independently audited 52.875° endpoint."""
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
frames={p['elev']:p for p in read(grid)['poses']}
pins=lambda degree:boundary_targets(rest,fixed,classes,frames[degree],center,scale)
p=items/'batch'/'batch-volume-and-surface-only.npz'
proof=read(items/'batch-proof'/'swept-52875-to-53125.json')
assert proof['allAssignedIntervalsPassed'] and proof['batchArchiveSha256']==sha(p)
with np.load(p,allow_pickle=False) as z:
    assert np.array_equal(z['faces'],faces) and z['angles'].tolist()==[52.875,53,53.125]
    prev,src=z['nodes'][-2:].astype(float)
assert np.array_equal(src[fixed],pins(53.125).astype('f4'))
F=lambda z:solid.edges(z)@solid.inverse
T=solid.tets
row=np.broadcast_to(np.arange(len(T))[:,None,None],(len(T),4,3)).ravel()
col=(3*T[:,:,None]+np.arange(3)).ravel()
temp=items/'5325-lattice-contact';temp.mkdir(exist_ok=True)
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
q=items/'rejected-tests'/'unaccepted-velocity-0.7.npz'
assert sha(q)=='6c7490616cdb61072eeceeaa72a38817bfdaad4ddb28425cb01b927303272753'
with np.load(q,allow_pickle=False) as a:
    assert np.array_equal(a['faces'],faces) and a['angles'].tolist()==[53.25]
    z=a['nodes'].astype(float)
assert np.array_equal(z[fixed],pins(53.25).astype('f4'))
P=round32(src)
start=F(P)
focus=[(43169,43984),(43171,43984),(43169,43983),(43171,43983)]
core=np.unique(faces[np.r_[focus].ravel()])
ring=np.unique(T[np.isin(T,core).any(1)])
region=np.flatnonzero(np.isin(T,ring).any(1))
nodes=np.intersect1d(solid.free,ring)
cols=(3*nodes[:,None]+np.arange(3)).ravel()
k=len(cols)
A=faces[43169]; B=faces[43984]
axis,good=axes_at(P[A][None],P[B][None])
gl,hl=oriented_gaps(P[A][None],P[B][None],axis)
G0=np.r_[gl[0],hl[0]]
dirs=np.r_[axis[0],-axis[0]]
valid=np.tile(good[0],2)&(G0>1e-8)
r0=np.argsort(-G0)
assert valid.any()
def cubic_repair(z0,direction,minGap):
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
    assert np.array_equal(x[fixed],z0[fixed])
    return x,progress

results=[]
for j in r0[valid[r0]][:5]:
    direction=dirs[j]
    assert np.isclose(np.linalg.norm(direction),1)
    for targetGap in (.00010,.00030):
        # Fixed-axis inequalities give an actual whole-step separator if
        # the archived start and quantized end both satisfy them.
        rows=[]
        lower=[]
        upper=[]
        Dmax=.008
        E=eye(k,format='csr')
        for time in (.125,.25,.375,.5,.625,.75,.875,1.):
            mid=(1-time)*P+time*z
            v=np.linalg.det(F(mid))[region]
            D=grad(mid)[region][:,cols]*time
            pad=np.clip(.30*np.minimum(v-.95,1.05-v),5e-7,1.5e-5)
            rows.append(D);lower.append(.95+pad-v);upper.append(1.05-pad-v)
        geometry=[]
        for u in A:
            for v in B:
                d=np.zeros(z.size);d[3*v:3*v+3]+=direction;d[3*u:3*u+3]-=direction
                gap=float((z[v]-z[u])@direction)
                geometry.append(csr_matrix(d[cols][None]))
                lower.append(np.array([targetGap-gap]));upper.append(np.array([np.inf]))
        H=vstack(rows+geometry,format='csr');lo2=np.concatenate(lower);hi2=np.concatenate(upper)
        active=np.isfinite(hi2)
        col1=csr_matrix(-np.ones((int(active.sum()),1))); col2=csr_matrix(-np.ones((len(lo2),1)))
        y1=csr_matrix((int(active.sum()),1));y2=csr_matrix((len(lo2),1))
        zero=csr_matrix((k,1)); radius=csr_matrix(-np.ones((k,1)))
        lp=vstack([hstack([H[active],col1,y1]),hstack([-H,col2,y2]),hstack([E,zero,radius]),
                   hstack([-E,zero,radius])],format='csr')
        opt=linprog(np.r_[np.zeros(k),100.,1.],A_ub=lp,b_ub=np.r_[hi2[active],-lo2,np.zeros(2*k)],
             bounds=[(-Dmax,Dmax)]*k+[(0,None),(0,Dmax)],method='highs',options={'time_limit':30})
        record=dict(axis=int(j),startGap=float(G0[j]),targetGapMm=targetGap,status=int(opt.status),releaseEligible=False)
        if opt.success:
            w=z.copy();w[nodes]+=opt.x[:-2].reshape(-1,3)
            assert np.array_equal(w[fixed],z[fixed])
            R,tail=cubic_repair(round32(w),direction,targetGap*.5)
            record['tail']=tail
            cert=certify(start,F(R))
            d=screen_linear_motion(P[:n],R[:n],faces)
            g=audit_shared_motion(P[:n],R[:n],faces)
            record.update(linearSlack=float(opt.x[-2]),correctionMm=float(np.linalg.norm(R-z,axis=1).max()),
                   endpointGapMm=float((R[B]@direction).min()-(R[A]@direction).max()),
                   volumeUnresolved=cert['unresolvedCount'],volumeIds=cert['unresolvedIds'][:48],
                   distinct=d['unresolved'],shared=[x['unresolved'] for x in g['groups']])
            if cert['allElementsWithinGuard'] and d['allNonadjacentPairsSeparatedByScreen'] and g['allSharedPairsSeparatedBeyondSharedFeature']:
                fname=temp/'53.25-volume-surface-only.npz'
                np.savez_compressed(fname,nodes=R.astype('f4'),angles=[53.25],faces=faces)
                record['candidateSha256']=sha(fname)
        results.append(record)
        print('LATTICE_CONTACT '+json.dumps(record,allow_nan=False),flush=True)
        (temp/'trial.json').write_text(json.dumps(results,allow_nan=False,indent=2)+'\n')
        if 'candidateSha256' in record:raise SystemExit(0)
