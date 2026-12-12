"""Resume at verified 45 degrees and solve coupled neighboring volume constraints."""
import hashlib, json, os, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation
from scipy.sparse import eye, hstack, vstack, csr_matrix
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import lsmr
from volumetric_reference import Solid
from material_pose import boundary_targets
from sparse_volume_blocks import repair_blocks
from repair_sweep_endpoint import repair_sweep_endpoint
from coupled_tet_frontier import repair_coupled_volume
from volumetric_preconditioner import coupled_boundary_predictor
from linear_volume_band import certify, controls
from linear_swept_separation import screen_linear_motion, axes_at
from linear_shared_feature import audit_shared_motion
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
coverage={'bones':[{'key':'b','boneId':'clavicle','file':'FMA13322.stl'},
                   {'key':'scapula','boneId':'scapula','file':'FMA13395.stl'}]}
cal=read(Path('experiment/docs/validation/v076/source-bones/browser-numeric/rig-calibration.json'))
bones=atlas_bones(coverage,cal,center,scale)
assert [b['sha256'] for b in bones]==['f340050375ea4397a85082fb7bd68ea553d52f4718656599804ecf8f4c7768be','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b']
contact=ActualBoneContact(s,bones,center,scale)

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



old=items/'previous'
manifest=read(old/'wide-study.json')
assert manifest['lastDegree']==53.625 and manifest['gridSha256']==grid_sha
assert [r['elev'] for r in manifest['rows']]==[53.625,53.75]
assert manifest['rows'][0]['canSeedNextDiagnostic'] and not manifest['rows'][1]['canSeedNextDiagnostic']
assert manifest['file']=='45-56-isochoric-strain.npz'
independent=read(items/'certified/swept-535-to-53625.json')
assert independent['allAssignedIntervalsPassed'] and independent['rows'][0]['angles']==[53.5,53.625]
assert independent['frameGridSha256']==grid_sha and independent['shapesSha256']==manifest['sha256']
src=old/manifest['file']
assert sha(src)==manifest['sha256']
with np.load(src,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],[45,45.5,46,46.5,47,47.5,48,48.5,49,49.25,49.5,49.75,50]+[50.25+i/4 for i in range(12)]+[53.125,53.25,53.375,53.5,53.625]) and np.array_equal(faces,f['faces'])
    packed=[x.copy() for x in f['nodes']]
    angles=f['angles'].tolist()
pins=lambda pose:boundary_targets(rest,fixed,classes,pose,center,scale)
assert all(np.linalg.norm(x[fixed]-pins(ps[round((angles[i]-45)*8)]),axis=1).max()<1e-8 for i,x in enumerate(packed))
patch=np.unique(faces[[41313,41314,41323,41329]])
assert patch.tolist()==[2659,2660,2662,2663,2667,2670] and (classes[patch]<0).all()
assert 2660 in patch and classes[2660]<0
patch=patch[patch!=2660]
anchor=packed[0][patch].copy()
relative=anchor-anchor.mean(0)
offending_faces=[25772,25774,26981,26982]
new_patch=np.unique(faces[offending_faces])
new_patch=np.setdiff1d(new_patch,fixed)
mode=1
block=c['tets'][57953]
overlap=np.intersect1d(new_patch,block)
neck_core=faces[26981]
assert len(overlap)>0 and not np.isin(new_patch,patch).any()
def derivative_at_seed(i):
    prev=packed[-1]
    H=prev[block].copy()
    fn=lambda z:float(np.linalg.det((z[1:]-z[:1]).T@solid.inverse[57953]))
    origin=fn(H)
    index=int(np.flatnonzero(block==i)[0])
    vals=[]
    for d in range(3):
        K=H.copy();K[index,d]+=.001
        vals.append((fn(K)-origin)/.001)
    return float(np.linalg.norm(vals))
ranked=sorted((int(i) for i in overlap),key=lambda i:(int(i in neck_core),-derivative_at_seed(i)))
release=np.asarray(ranked[:mode] if mode<3 else ranked,dtype=int)
new_patch=np.setdiff1d(new_patch,release)
print('EDGE_PATCH_SCOPE '+json.dumps(dict(mode=mode,volumeTet=block.tolist(),
    patch=new_patch.tolist(),freed=release.tolist(),fixed=fixed[np.isin(fixed,block)].tolist())),flush=True)
assert len(new_patch)>=3
special=np.intersect1d(np.union1d(patch,new_patch),c['tets'][63508])
print('EDGE_PRIORITY_SCOPE '+json.dumps(dict(focus=c['tets'][63508].tolist(),tethered=special.tolist(),
    classes=classes[c['tets'][63508]].tolist())),flush=True)
mode=int('2667')
if mode:
    assert mode in special and classes[mode]<0
    candidate=mode
    print('EDGE_RELEASE_CANDIDATE '+json.dumps(dict(v=candidate,incidentFaces=
        [f for f in [41313,41314,41323,41329] if candidate in faces[f]])),flush=True)
    patch=patch[patch!=candidate]
    new_patch=new_patch[new_patch!=candidate]
    anchor=packed[0][patch].copy()
    relative=anchor-anchor.mean(0)
new_relative=packed[12][new_patch]-packed[12][new_patch].mean(0)
lock=np.union1d(np.union1d(solid.fixed,patch),new_patch)

local=Solid(rest,c['tets'],lock,element_weights=c['weights'])
lock_attach_idx=np.searchsorted(lock,fixed)
lock_patch_idx=np.searchsorted(lock,patch)
new_patch_idx=np.searchsorted(lock,new_patch)
def prelock(previous,current,target,gain):
    desired=current[lock].copy()
    desired[lock_attach_idx]=target
    centroid=current[patch].mean(0)+gain*(current[patch]-previous[patch]).mean(0)
    desired[lock_patch_idx]=centroid+relative
    return local.predict_boundary(current+gain*(current-previous),desired)
F=lambda z:solid.edges(z.astype('f4').astype(float))@solid.inverse
bad=lambda j:int(((j<.95)|(j>1.05)).sum())
def report(z):
    A=F(z); j=np.linalg.det(A); s=np.linalg.svd(A,compute_uv=False)
    return dict(nonpositive=int((j<=1e-9).sum()),outsideFloat32=bad(j),minJ=float(j.min()),maxJ=float(j.max()),
                minStretch=float(s[:,-1].min()),maxStretch=float(s[:,0].max()),
                extremeCount=int(((s[:,-1]<.2)|(s[:,0]>5)).sum()))

area=items/'wide-study'; area.mkdir(exist_ok=True)
summary=dict(gridSha256=grid_sha,inheritedShapeSha256=sha(src),acceptedForRelease=False,rows=[])
as32=lambda x:x.astype('f4').astype(float)
def rebalance(start):
    x=start.copy()
    hist=[]
    cell=local.tets
    xyz=cell[:,:,None]*3+np.arange(3)
    free=(local.free[:,None]*3+np.arange(3)).ravel()
    grads=np.concatenate((-local.inverse.sum(1)[:,None,:],local.inverse),axis=1)
    rid=np.broadcast_to(np.arange(len(cell))[:,None,None],xyz.shape)
    score=lambda v:float(np.linalg.norm(np.maximum(np.abs(v-1)-.045,0)))
    for k in range(8):
        A=F(x)
        J=np.linalg.det(A)
        if bad(J)==0 or J.min()<=0:break
        coeff=np.einsum('tij,taj->tai',np.linalg.inv(A).transpose(0,2,1),grads)*J[:,None,None]
        goal=np.clip(J,.961,1.039)-J
        weights=np.where(np.abs(J-1)>.038,1.,.21)
        M=coo_matrix(((coeff*weights[:,None,None]).ravel(),(rid.ravel(),xyz.ravel())),
                     shape=(len(cell),x.size)).tocsr()[:,free]
        delta=lsmr(M,goal*weights,damp=.2,atol=2e-5,btol=2e-5,maxiter=180)[0].reshape(-1,3)
        peak=np.linalg.norm(delta,axis=1).max()
        if not np.isfinite(peak) or peak<=0:break
        delta*=min(1.,.012/peak)
        candidates=[]
        for rate in (1.,.5,.25):
            y=x.copy();y[local.free]+=rate*delta
            if np.linalg.norm(y-start,axis=1).max()>.025:continue
            jy=np.linalg.det(F(y))
            v=score(jy)
            if jy.min()>0 and v<score(J):candidates.append((v,bad(jy),y))
        if not candidates:break
        v,b,x=min(candidates,key=lambda q:q[:2])
        hist.append(dict(outside=b,score=v))
    assert np.array_equal(x[local.fixed],start[local.fixed])
    return x,hist

def separating_rows(previous, proposal):
    pairs=[(41314,41329),(41340,41901),(41341,41901),(43169,43984),
           (41340,41896),(41341,41896),(43171,43984),(43169,43983),(43171,43983)]
    result=[]
    for fa,fb in pairs:
        a,b=faces[fa],faces[fb]
        c=np.intersect1d(a,b)
        ao=np.setdiff1d(a,c);bo=np.setdiff1d(b,c)
        witnessed=[]
        for phase in (0.,.25,.5,.75,1.):
            pose=(1-phase)*previous+phase*proposal
            base,good=axes_at(pose[a][None],pose[b][None])
            witnessed.append(base[0][good[0]])
            if len(c):
                ca=pose[ao].mean(0)-pose[c].mean(0)
                cb=pose[bo].mean(0)-pose[c].mean(0)
                witnessed.append(np.vstack((cb-ca,cb,-ca)))
        dirs=np.vstack(witnessed)
        if len(c):
            ca=previous[ao].mean(0)-previous[c].mean(0)
            cb=previous[bo].mean(0)-previous[c].mean(0)
            dirs=np.vstack((dirs,cb-ca,cb,-ca))
        if len(c)==2:
            edge=previous[c[1]]-previous[c[0]]
            edge/=np.linalg.norm(edge)
            dirs-=np.outer(dirs@edge,edge)
        lengths=np.linalg.norm(dirs,axis=1)
        dirs=dirs[lengths>1e-13]/lengths[lengths>1e-13,None]
        dirs=np.vstack((dirs,-dirs))
        links=[(int(u),int(v)) for u in a for v in b] if not len(c) else (
            [(int(u),int(v)) for u in ao for v in c]+[(int(u),int(v)) for u in c for v in bo])
        G=np.stack([previous[v]-previous[u] for u,v in links])
        H=np.stack([proposal[v]-proposal[u] for u,v in links])
        start=(G@dirs.T).min(0)
        end=(H@dirs.T).min(0)
        valid=np.flatnonzero(start>1e-7)
        if not len(valid):continue
        # Pick a projection that remains viable as the shape rotates, not
        # merely the largest gap at the start. Exact swept tests remain final.
        i=int(valid[np.argmax(np.minimum(start[valid],end[valid])+.03*start[valid])])
        gap=float(start[i])
        result.extend((u,v,dirs[i],min(.00025,.10*gap)) for u,v in links)
    return result

def repair_with_slack(previous, seed, balanced=None):
    # Sequential sparse LP. Slack guides the optimizer only; actual acceptance
    # below still tests the unmodified guard against every tet and every time.
    x=seed.copy() if balanced is None else balanced.copy(); t=local.tets
    history=[]
    def violation(z):
        values=np.stack([np.linalg.det(F((1-a)*previous+a*z)) for a in (.25,.5,.75,1.)])
        err=np.maximum(np.abs(values-1.)-.05,0.)
        return values,err,(float(err.sum()),float(err.max()))
    for k in range(8):
        contacts=separating_rows(previous,x)
        contact_nodes=np.unique([v for u,w,_,_ in contacts for v in (u,w)]).astype(int)
        j,err,score=violation(x)
        exact=certify(F(previous),F(x))
        if exact['allElementsWithinGuard']:break
        bad_ids=np.array(exact['unresolvedIds'],dtype=int)
        incident=np.unique(t[bad_ids])
        ring=np.flatnonzero(np.isin(t,incident).sum(1)>=2)
        neighborhood=np.union1d(np.union1d(incident,np.unique(t[ring])),contact_nodes)
        # A small residual can be load trapped near artificial holds. Give
        # the neighboring elements room to share it without changing pins.
        if 0<len(bad_ids)<=55:
            extra=np.flatnonzero(np.isin(t,neighborhood).any(1))
            neighborhood=np.union1d(neighborhood,np.unique(t[extra]))
        chosen=np.intersect1d(neighborhood,local.free)
        if not len(chosen):break
        # Protect every element incident to writable vertices. Sampled rows
        # that are currently far from the band are added when they fail.
        touched=np.flatnonzero(np.isin(t,chosen).any(1))
        ids=np.full(len(x),-1,dtype=int);ids[chosen]=np.arange(len(chosen))
        parts=[]; target=[]; priorities=[]
        for a,q in zip((.25,.5,.75,1.),j):
            use=touched if a==1. else touched[np.abs(q[touched]-1.)>=.043]
            if not len(use):continue
            cells=t[use]; inv=local.inverse[use]
            z=(1.-a)*previous[cells]+a*x[cells]
            D=(z[:,1:]-z[:,:1]).transpose(0,2,1)@inv
            u,v,w=D.transpose(2,0,1)
            C=np.stack((np.cross(v,w),np.cross(w,u),np.cross(u,v)),axis=2)
            G=np.concatenate((-inv.sum(1)[:,None,:],inv),axis=1)
            d=(G@C.transpose(0,2,1))*a
            slots=ids[cells]
            ix=slots[:,:,None]*3+np.arange(3)
            mask=np.broadcast_to((slots>=0)[:,:,None],ix.shape)
            rows=np.broadcast_to(np.arange(len(use))[:,None,None],ix.shape)
            parts.append(coo_matrix((d[mask],(rows[mask],ix[mask])),shape=(len(use),3*len(chosen))).tocsr())
            target.append(np.linalg.det(D))
            priorities.append(np.where(np.isin(use,[64033,8046,63508,62614]),6.,1.))
        M=vstack(parts,format='csr'); j0=np.concatenate(target); n,m=M.shape
        I=eye(n,format='csr')
        Z=csr_matrix((n,m)); V=csr_matrix((m,n)); U=eye(m,format='csr')
        groups=coo_matrix((np.ones(m),(np.repeat(np.arange(m//3),3),np.arange(m))),
                          shape=(m//3,m)).tocsr()
        left=csr_matrix((m//3,2*m+n))
        A=vstack((hstack((M,-M,-I,Z)),hstack((-M,M,-I,Z)),
                  hstack((U,-U,V,-U)),hstack((-U,U,V,-U)),
                  hstack((left,groups))),format='csr')
        cum=(x[chosen]-seed[chosen]).ravel()
        rhs=np.r_[1.04984-j0,j0-.95016,-cum,cum,np.full(m//3,.035-1e-8)]
        if contacts:
            entries=[]; target_contact=[]
            for r,(u,v,norm,margin) in enumerate(contacts):
                target_contact.append(float((x[v]-x[u])@norm)-margin)
                for s,node in ((1,u),(-1,v)):
                    j=int(ids[node])
                    if j>=0:
                        entries.extend((r,3*j+k,float(s*norm[k])) for k in range(3))
            st=np.asarray(entries,dtype=float).reshape(-1,3)
            C=coo_matrix((st[:,2],(st[:,0].astype(int),st[:,1].astype(int))),shape=(len(contacts),m)).tocsr()
            A=vstack((A,hstack((C,-C,csr_matrix((len(contacts),n+m))))),format='csr')
            rhs=np.r_[rhs,target_contact]
        peakCol=csr_matrix((A.shape[0],1))
        maxRows=hstack((csr_matrix((n,2*m)),I,csr_matrix((n,m)),-np.ones((n,1))),format='csr')
        A=vstack((hstack((A,peakCol),format='csr'),maxRows),format='csr')
        rhs=np.r_[rhs,np.zeros(n)]
        cost=np.r_[np.full(2*m,.0012),np.ones(n),np.full(m,.00005),75.]
        opt=linprog(cost,A_ub=A,b_ub=rhs,bounds=[(0,.035)]*(2*m)+[(0,None)]*(n+m+1),
                    method='highs',options={'time_limit':35})
        record=dict(iteration=k,writable=len(chosen),affected=len(touched),sampleConstraints=n,
                    status=int(opt.status),unresolvedBefore=len(bad_ids),before=score,
                    peakSlack=float(opt.x[-1]) if opt.success else None, separatingRows=len(contacts))
        history.append(record)
        if not opt.success:break
        d=(opt.x[:m]-opt.x[m:2*m]).reshape(-1,3)
        options=[]
        for rate in (1.,.75,.5,.25,.125):
            z=x.copy();z[chosen]+=rate*d
            if np.linalg.norm(z-seed,axis=1).max()>.035:continue
            val,err2,sc=violation(z)
            cert=certify(F(previous),F(z))
            if val.min()>0 and (sc<score or cert['allElementsWithinGuard']):
                options.append(((cert['unresolvedCount'],*sc),z))
        if not options:break
        sc,x=min(options,key=lambda t:t[0]);record['after']=sc
    assert np.array_equal(x[lock],seed[lock])
    return x,history

def sphere_tail(previous,candidate,seed):
    x=candidate.copy()
    initial=certify(F(previous),F(x))
    ids=np.array(initial['unresolvedIds'],dtype=int)
    t=local.tets
    report=dict(initial=ids.tolist(),used=False,trials=[])
    if not 0<len(ids)<=12:return x,report
    base=np.unique(t[ids]); active_count=len(ids)
    def critical_times(index,start,end):
        ctrl=controls(start[index],end[index])
        lo=ctrl[:,0]; b=3*(ctrl[:,1]-lo)
        c=3*(ctrl[:,2]-2*ctrl[:,1]+lo)
        d=ctrl[:,3]-3*ctrl[:,2]+3*ctrl[:,1]-lo
        phases={.25,.5,.75,1.}
        for a1,a2,a3 in zip(b,c,d):
            coeff=np.trim_zeros([3*a3,2*a2,a1],'f')
            if len(coeff)<=1:continue
            for root in np.roots(coeff):
                if abs(np.imag(root))<1e-10 and 2e-5<float(np.real(root))<.99998:
                    phases.add(float(np.real(root)))
        return np.array(sorted(phases))
    for min_shared in (3,2,1):
        rows=np.flatnonzero(np.isin(t,base).sum(1)>=min_shared)
        nodes=np.intersect1d(np.unique(t[rows]),local.free)
        if not 0<len(nodes)<=128:continue
        ends=np.flatnonzero(np.isin(t,nodes).any(1))
        phase=critical_times(ids,F(previous),F(x))
        cells=t[ends]; inv=local.inverse[ends]
        lookup=np.full(len(x),-1);lookup[nodes]=np.arange(len(nodes))
        local_ids=lookup[cells]
        active=local_ids>=0
        cells_final=x[cells]; cells_prev=previous[cells]
        shape=phase[:,None,None,None]*cells_final[None]+(1.-phase[:,None,None,None])*cells_prev[None]
        vols=np.linalg.det((shape[:,:,1:]-shape[:,:,:1]).transpose(0,1,3,2)@inv)
        mask=(np.abs(vols-1.)>=.038)|np.isin(ends,ids)[None,:]
        ks,ts=np.nonzero(mask)
        n=len(nodes); dof=3*n
        ray=phase[ks]
        elems=cells[ts]; loc=local_ids[ts]
        writable=active[ts]
        io=inv[ts]
        G=np.concatenate((-io.sum(1)[:,None,:],io),axis=1)
        r=np.broadcast_to(np.arange(len(ts))[:,None,None],(len(ts),4,3))[np.broadcast_to(writable[:,:,None],(len(ts),4,3))]
        c=(loc[:,:,None]*3+np.arange(3)[None,None,:])[np.broadcast_to(writable[:,:,None],(len(ts),4,3))]
        prior=x[nodes]-seed[nodes]
        direct=np.arange(dof).reshape(n,3)
        stored=None
        cache=None
        def values(delta):
            nonlocal stored,cache
            if stored is not None and np.array_equal(delta,stored):return cache
            d=delta.reshape(n,3)
            d0=prior+d
            z=shape[ks,ts].copy()
            z[writable]+=d[loc[writable]]*np.broadcast_to(ray[:,None],writable.shape)[writable,None]
            F0=(z[:,1:]-z[:,:1]).transpose(0,2,1)@io
            u,v,w=F0.transpose(2,0,1)
            C=np.stack((np.cross(v,w),np.cross(w,u),np.cross(u,v)),axis=2)
            J=np.einsum('ij,ij->i',u,C[:,:,0])
            grads=(G@C.transpose(0,2,1))*ray[:,None,None]
            jac=np.zeros((len(ts),dof));np.add.at(jac,(r,c),grads[writable].ravel())
            bound=(.035-1e-7)**2-np.sum(d0*d0,axis=1)
            bjac=np.zeros((n,dof));bjac[np.arange(n)[:,None],direct]=-2*d0
            margin=np.minimum(.00012,.00008*ray+2e-7)
            cache=np.r_[J-(.95+margin),(1.05-margin)-J,bound],np.vstack((jac,-jac,bjac))
            stored=delta.copy()
            return cache
        con=dict(type='ineq',fun=lambda d:values(d)[0],jac=lambda d:values(d)[1])
        res=minimize(lambda d:.5*float(d@d),np.zeros(dof),jac=lambda d:d,constraints=[con],
                     method='SLSQP',bounds=[(-.035,.035)]*dof,options=dict(ftol=1e-10,maxiter=65))
        z=x.copy();z[nodes]+=res.x.reshape(n,3)
        mm=float(np.linalg.norm(z-seed,axis=1).max())
        result=certify(F(previous),F(z))
        report['trials'].append(dict(overlap=min_shared,nodes=n,sampledRows=len(ts),criticalPhases=phase.tolist(),success=bool(res.success),
             message=str(res.message),scaleMm=mm,remaining=result['unresolvedIds']))
        if mm<=.035 and result['unresolvedCount']<active_count:
            assert np.array_equal(z[lock],seed[lock])
            x=z;report['used']=True;active_count=result['unresolvedCount']
            if not active_count:return x,report
            ids=np.array(result['unresolvedIds'],dtype=int)
            base=np.unique(t[ids])
    return x,report

regional=read(items/'certified/regional-strain-history.json')
assert regional['shapeSha256']==manifest['sha256']
group,=[g for g in regional['regions'] if g['worstTet']==77587]
focus=np.array(group['centroidMm'])
radial=np.linalg.norm(rest[local.tets].mean(1)-focus,axis=1)
def strain_predictor(x,fraction):
    # The physical attachment set and tested fold landmarks remain fixed.
    # Compare the same hotspot with a bounded source-space shoulder profile. 
    """Pull logarithmic stretches toward isotropy, retaining local product.
    Work on an incident ring only: least-squares residuals at adjacent cells
    and displacement damping spread the change around the hot spot."""
    base=F(x)
    u,sv,vt=np.linalg.svd(base)
    assert np.linalg.det(base).min()>0 and (sv>0).all()
    logsv=np.log(sv)
    spread=logsv-logsv.mean(1,keepdims=True)
    peak=np.abs(spread).max(1)
    hot=np.flatnonzero((peak>np.log(3))&(radial<18.))
    nodes=np.intersect1d(np.unique(local.tets[hot]),local.free)
    diag=dict(activeElements=int(len(hot)),activeVertices=int(len(nodes)),fraction=fraction)
    if not len(nodes):return x,diag
    ring=np.flatnonzero(np.isin(local.tets,nodes).any(1))
    elems=local.tets[ring]
    grads=np.concatenate((-local.inverse[ring].sum(1)[:,None,:],local.inverse[ring]),axis=1)
    ids=np.full(len(x),-1,dtype=int)
    ids[nodes]=np.arange(len(nodes))
    cols=np.broadcast_to(ids[elems][:,:,None],grads.shape)
    rows=np.broadcast_to((3*np.arange(len(ring))[:,None]+np.arange(3))[:,None,:],grads.shape)
    idx=cols>=0
    G=coo_matrix((grads[idx],(rows[idx],cols[idx])),shape=(len(ring)*3,len(nodes))).tocsr()
    w=np.sqrt(np.clip(local.weights[ring]/np.median(local.weights[ring]),.1,10.))
    taper=np.clip((18.-radial[ring])/8.,0.,1.)
    select=taper*np.maximum(0.,1-np.log(3)/peak[ring].clip(1e-12))
    reduced=np.exp(logsv[ring]-fraction*select[:,None]*spread[ring])
    adjusted=(u[ring]*reduced[:,None,:])@vt[ring]
    target=(adjusted-base[ring]).transpose(0,2,1).reshape(-1,3)
    ww=np.repeat(w,3)
    M=diags(ww)@G
    shifts=np.stack([lsmr(M,ww*target[:,k],damp=.12,atol=1e-6,btol=1e-6,maxiter=120)[0]
                     for k in range(3)],axis=1)
    # Soft predictor only. Actual acceptance is the same independently
    # checked finite-strain, swept surface and bone-contact gates.
    shifts*=np.minimum(1.,.027/np.maximum(np.abs(shifts).sum(1),1e-20))[:,None]
    for rate in (1.,.5,.25,.125):
        z=x.copy(); z[nodes]+=rate*shifts
        trial=F(z)
        if np.linalg.det(trial).min()<=0:continue
        v=np.log(np.linalg.svd(trial,compute_uv=False))
        score=lambda q:float(np.maximum(np.abs(q-q.mean(1,keepdims=True))-np.log(3),0.).sum())
        if score(v)<score(logsv):
            assert np.array_equal(z[lock],x[lock])
            diag.update(rate=rate,fromScore=score(logsv),toScore=score(v),maxCorrection=float(np.linalg.norm(z-x,axis=1).max()))
            return z,diag
    return x,diag

def quality(z):
    sv=np.linalg.svd(F(z),compute_uv=False)
    v=np.log(sv)
    spread=np.abs(v-v.mean(1,keepdims=True)).max(1)
    hot=radial<18.
    selected=(sv[:,0]>5)|(sv[:,2]<.2)
    return dict(spreadScore=float(np.maximum(spread[hot]-np.log(3),0.).sum()),
        worstProbeCompression=float(sv[77587,-1]), worstProbeStretch=float(sv[77587,0]),
        shoulderExtremeTets=int((selected&hot).sum()), wholeExtremeTets=int(selected.sum()),
        shoulderWorstCompression=float(sv[hot,-1].min()), shoulderWorstStretch=float(sv[hot,0].max()))
def score(z):
    q=quality(z)
    return q['spreadScore']
relief=read(items/'relief/wide-study.json')
assert relief['rows'][0]['angle']==45 and relief['rows'][1]['angle']==50
assert relief['inheritedShapeSha256']==sha(src)
assert all(any(t.get('eligibleForPoseComparison') and t['quality']['worstProbeCompression']>row['baseline']['worstProbeCompression']
               for t in row['trials']) for row in relief['rows'][:2])
early=read(items/'early/wide-study.json')
prefix_path=items/'early/45-50-shoulder-relief-path.npz'
assert early['file']==prefix_path.name and early['lastDegree']==48.5
assert early['gridSha256']==grid_sha and early['inheritedShapeSha256']==sha(src) and sha(prefix_path)==early['sha256']
clearance=read(items/'early-cert/swept-45-to-485-early-relief.json')
assert clearance['allAssignedIntervalsPassed'] and clearance['shapesSha256']==sha(prefix_path)
assert clearance['rows'][-1]['angles']==[48,48.5]
with np.load(prefix_path,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],angles[:8]) and np.array_equal(f['faces'],faces)
    points=f['angles'].tolist();saved=[z.copy() for z in f['nodes']]
assert saved[0].tobytes()==packed[0].tobytes()
def no_worse(q,b):
    return (q['spreadScore']<b['spreadScore'] and q['worstProbeCompression']>=b['worstProbeCompression'] and
            q['worstProbeStretch']<=b['worstProbeStretch'] and
            q['shoulderWorstCompression']>=b['shoulderWorstCompression'] and
            q['shoulderWorstStretch']<=b['shoulderWorstStretch'])
def exact_patch(previous,x,reference,baseline):
    start=certify(F(previous),F(x))
    ids=np.array(start['unresolvedIds'],dtype=int)
    info=dict(unresolved=ids.tolist(), repair=[])
    if not 0<len(ids)<=3 or not no_worse(quality(x),baseline):return x,info
    tet=local.tets
    band=np.flatnonzero(radial<18.)
    sing=np.linalg.svd(F(x)[band],compute_uv=False)
    union=band[[np.argmin(sing[:,2]),np.argmax(sing[:,0])]]
    held=np.union1d(lock,np.unique(tet[np.r_[77587,union]]))
    fixed_set=np.unique(tet[ids])
    free=np.setdiff1d(fixed_set,held)
    prev_F=F(previous)
    def extrema(B):
        d0=B[:,0]; d1=3*(B[:,1]-d0);d2=3*(B[:,2]-2*B[:,1]+d0)
        d3=B[:,3]-3*B[:,2]+3*B[:,1]-d0
        out=[d0,B[:,3]]
        desc=(2*d2)**2-12*d3*d1
        for sign in (-1.,1.):
            rt=np.divide(-2*d2+sign*np.sqrt(np.maximum(desc,0.)), 6*d3,
                         out=np.zeros_like(d3),where=np.abs(d3)>1e-14)
            rt=np.where((desc>=0)&(rt>0)&(rt<1),rt,0.)
            out.append(((d3*rt+d2)*rt+d1)*rt+d0)
        rt=np.divide(-d1,2*d2,out=np.zeros_like(d2),where=np.abs(d2)>1e-14)
        rt=np.where((np.abs(d3)<=1e-14)&(rt>0)&(rt<1),rt,0.)
        out.append((d2*rt+d1)*rt+d0)
        return np.min(out,axis=0),np.max(out,axis=0)
    for ring in (0,1):
        if ring:
            near=np.flatnonzero(np.isin(tet,fixed_set).sum(1)>=2)
            free=np.setdiff1d(np.unique(tet[near]),held)
        if not len(free):continue
        active=np.flatnonzero(np.isin(tet,free).any(1))
        if len(free)>45:continue
        cell=tet[active]; inv=solid.inverse[active]; base=np.searchsorted(active,ids)
        if not np.isin(ids,active).all():continue
        def current(d):
            z=x.copy();z[free]+=d.reshape(-1,3);return z
        J0=np.linalg.det(prev_F[active])
        # Estimate float32 storage error from one ULP per component,
        # propagated through the material gradient and current cofactor.
        P=x[cell]
        unc=np.abs(np.spacing(P.astype('f4')).astype(float))
        grad=np.concatenate((-inv.sum(1)[:,None,:],inv),axis=1)
        D=(P[:,1:]-P[:,:1]).transpose(0,2,1)@inv
        cof=np.stack((np.cross(D[:,:,1],D[:,:,2]),np.cross(D[:,:,2],D[:,:,0]),np.cross(D[:,:,0],D[:,:,1])),axis=2)
        bound=(unc*np.abs(grad@cof.transpose(0,2,1))).sum(axis=(1,2))
        margin=np.minimum(np.maximum(6*bound,.000012),.45*np.maximum(0.,np.minimum(J0-.95,1.05-J0)))
        def constraint(d):
            z=current(d)
            k=z[cell]
            new=(k[:,1:]-k[:,:1]).transpose(0,2,1)@inv
            lo,hi=extrema(controls(prev_F[active],new))
            radius=.035-np.linalg.norm(z[free]-reference[free],axis=1)
            return np.r_[lo-.95-margin,1.05-hi-margin,radius]
        fit=minimize(lambda d:float(np.dot(d,d)),np.zeros(len(free)*3),method='SLSQP',
                     bounds=[(-.008,.008)]*(len(free)*3),constraints=[{'type':'ineq','fun':constraint}],
                     options={'maxiter':65,'ftol':1e-12,'eps':1e-7})
        attempt=dict(ring=ring,free=len(free),status=int(fit.status),
                     residualMargin=margin[base].tolist(),residualUlpModel=bound[base].tolist(),
                     startJ=J0[base].tolist(),rounding=[])
        info['repair'].append(attempt)
        for step in (1.,1.15,1.35,1.7):
            y=current(step*fit.x)
            L=y[cell]; A=(L[:,1:]-L[:,:1]).transpose(0,2,1)@inv
            rounded=F(y)
            lo,hi=extrema(controls(prev_F[active],A))
            rlo,rhi=extrema(controls(prev_F[active],rounded[active]))
            guarded=certify(prev_F,rounded)
            attempt['rounding'].append(dict(step=step,remaining=guarded['unresolvedIds'],
                pre=[lo[base].tolist(),hi[base].tolist()],post=[rlo[base].tolist(),rhi[base].tolist()]))
            if guarded['allElementsWithinGuard'] and no_worse(quality(y),baseline) and np.linalg.norm(y-reference,axis=1).max()<=.035:
                return y,info
    return x,info
late=read(items/'quantized/wide-study.json')
late_path=items/'quantized/45-51-quantized-relief-path.npz'
assert late['file']==late_path.name and late['lastDegree']==50.5
assert late['gridSha256']==grid_sha and late['inheritedShapeSha256']==sha(src) and sha(late_path)==late['sha256']
check=read(items/'quantized-cert/swept-485-to-505-quantized-relief.json')
assert check['allAssignedIntervalsPassed'] and check['shapesSha256']==sha(late_path)
assert check['rows'][-1]['angles']==[50.25,50.5]
with np.load(late_path,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],angles[:15]) and np.array_equal(f['faces'],faces)
    assert f['nodes'][:8].tobytes()==np.asarray(saved).tobytes()
    points=f['angles'].tolist();saved=[z.copy() for z in f['nodes']]
targeted=read(items/'targeted/wide-study.json')
target_path=items/'targeted/45-535-targeted-relief-path.npz'
assert targeted['file']==target_path.name and targeted['lastDegree']==50.75
assert targeted['gridSha256']==grid_sha and targeted['inheritedShapeSha256']==sha(src) and sha(target_path)==targeted['sha256']
check2=read(items/'targeted-cert/swept-505-to-5075-targeted-relief.json')
assert check2['allAssignedIntervalsPassed'] and check2['shapesSha256']==sha(target_path)
assert check2['rows'][-1]['angles']==[50.5,50.75]
with np.load(target_path,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],angles[:16]) and np.array_equal(f['faces'],faces)
    assert f['nodes'][:15].tobytes()==np.asarray(saved).tobytes()
    points=f['angles'].tolist();saved=[z.copy() for z in f['nodes']]
def coupled_ring_repair(previous,x,reference,mode_nodes):
    # Commit neither isolated step. Keep the two repaired extreme cells
    # while solving the incident ring for jointly admissible volume.
    global local,lock
    saved_local,saved_lock=local,lock
    lock=np.union1d(saved_lock,np.asarray(mode_nodes,dtype=int))
    seed=reference.copy();seed[lock]=x[lock]
    local=Solid(rest,solid.tets,lock,element_weights=c['weights'])
    try:
        y,lp=repair_with_slack(previous,seed,balanced=x)
        if not certify(F(previous),F(y))['allElementsWithinGuard']:
            y,_=sphere_tail(previous,y,seed)
        y,_=repair_sweep_endpoint(local,previous,y,seed)
        assert np.array_equal(y[lock],x[lock])
        return y,lp
    finally:
        local,lock=saved_local,saved_lock

ring=read(items/'ring/wide-study.json')
ring_path=items/'ring/45-535-ring-relief-path.npz'
assert ring['file']==ring_path.name and ring['lastDegree']==52.75
assert ring['gridSha256']==grid_sha and ring['inheritedShapeSha256']==sha(src) and sha(ring_path)==ring['sha256']
ring_cert=read(items/'ring-cert/swept-5075-to-5275-ring-relief.json')
assert ring_cert['allAssignedIntervalsPassed'] and ring_cert['shapesSha256']==sha(ring_path)
assert ring_cert['rows'][-1]['angles']==[52.5,52.75]
with np.load(ring_path,allow_pickle=False) as f:
    assert np.array_equal(f['angles'],angles[:24]) and np.array_equal(f['faces'],faces)
    assert f['nodes'][:16].tobytes()==np.asarray(saved).tobytes()
    points=f['angles'].tolist();saved=[z.copy() for z in f['nodes']]
def relieve_max(previous,x,reference,baseline):
    current=quality(x)
    info=dict(before=current,tests=[])
    if no_worse(current,baseline) or current['spreadScore']>=baseline['spreadScore']:return x,info
    region=np.flatnonzero(radial<18.)
    prev_F=F(previous)
    def penalty(k):
        names=('worstProbeStretch','shoulderWorstStretch')
        return sum(max(0.,k[n]-baseline[n]) for n in names)+100*sum(max(0.,baseline[n]-k[n])
                     for n in ('worstProbeCompression','shoulderWorstCompression'))
    moves=set(); expensive=0
    for _ in range(3):
        H=F(x)
        U,sv,V=np.linalg.svd(H[region])
        hi=int(np.argmax(sv[:,0])); shoulder=int(region[hi])
        shoulder_excess=current['shoulderWorstStretch']-baseline['shoulderWorstStretch']
        probe_excess=current['worstProbeStretch']-baseline['worstProbeStretch']
        # Resolve the two limiting modes successively; leaving the four
        # probe nodes fixed in both stages blocked the previous 51° test.
        targets=[]
        compressed=int(region[np.argmin(sv[:,2])])
        c_gap=baseline['shoulderWorstCompression']-current['shoulderWorstCompression']
        p_gap=baseline['worstProbeCompression']-current['worstProbeCompression']
        if shoulder_excess>0:targets.append((shoulder,shoulder_excess,77587,.12,'upper'))
        if probe_excess>0:targets.append((77587,probe_excess,shoulder,.32,'upper'))
        if c_gap>0:targets.append((compressed,c_gap,shoulder,.003,'lower'))
        if p_gap>0 and compressed!=77587:targets.append((77587,p_gap,shoulder,.003,'lower'))
        improved=None
        for tet,excess,hold,limit,mode in targets:
            if excess>limit:continue
            holdids=np.r_[region[np.argmin(sv[:,2])],hold]
            protect=np.union1d(lock,np.unique(local.tets[holdids[holdids!=tet]]))
            nodes=local.tets[tet];allowed=np.flatnonzero(~np.isin(nodes,protect))
            if not len(allowed):continue
            inv=local.inverse[tet];g=np.vstack((-inv.sum(0),inv))[allowed]
            P=x[nodes]; D=(P[1:]-P[:1]).T@inv
            A,_,Z=np.linalg.svd(D)
            d1=g@np.outer(A[:,0],Z[0]).T
            co=np.stack((np.cross(D[:,1],D[:,2]),np.cross(D[:,2],D[:,0]),np.cross(D[:,0],D[:,1])),axis=1)
            dJ=g@co.T; dlo=g@np.outer(A[:,2],Z[2]).T
            grad=(d1 if mode=='upper' else dlo).ravel()
            other=(dlo if mode=='upper' else d1).ravel()
            constraints=np.column_stack((dJ.ravel(),other))
            constraints/=np.maximum(np.linalg.norm(constraints,axis=0),1e-16)
            shape=(grad-constraints@np.linalg.lstsq(constraints,grad,rcond=1e-8)[0]).reshape(-1,3)
            norm=float((shape*shape).sum())
            if norm<=1e-20:continue
            for m in (1.2,.8,1.65):
                pad=.0005 if mode=='upper' else .00004
                direction=-1 if mode=='upper' else 1
                offset=direction*float(m)*(excess+pad)*shape/norm
                y=x.copy();y[nodes[allowed]]+=offset
                if np.linalg.norm(y-reference,axis=1).max()>.035:continue
                q=quality(y); vol=certify(prev_F,F(y))
                info['tests'].append(dict(tet=tet,mode=mode,heldTet=hold,nodes=nodes.tolist(),factor=m,penalty=penalty(q),q=q,volume=vol['unresolvedIds']))
                if no_worse(q,baseline) and not vol['allElementsWithinGuard'] and vol['unresolvedCount']<=3:
                    y,more=exact_patch(previous,y,reference,baseline)
                    info['tests'][-1]['exactPatch']=more
                    q=quality(y);vol=certify(prev_F,F(y))
                if vol['allElementsWithinGuard'] and no_worse(q,baseline):return y,info
                # Accept a temporary predictor with a finite number of
                # adjacent volume residuals, never as a saved pose.
                if no_worse(q,baseline) and 0<vol['unresolvedCount']<=36 and expensive<1:
                    expensive+=1
                    mode_nodes=np.unique(np.r_[nodes,local.tets[hold],
                                               np.asarray(sorted(moves),dtype=int)])
                    print('EDGE_HALFSTEP_RING_BEGIN '+json.dumps(dict(tet=tet,mode=mode,residual=vol['unresolvedIds'],fixedNodes=mode_nodes.tolist())),flush=True)
                    repaired,lp=coupled_ring_repair(previous,y,reference,mode_nodes)
                    guards=certify(prev_F,F(repaired))
                    diag=dict(protectedNodes=mode_nodes.tolist(),volume=guards['unresolvedIds'],
                              q=quality(repaired),lp=lp,
                              maxDeviation=float(np.linalg.norm(repaired-reference,axis=1).max()))
                    info['tests'][-1]['coupledRing']=diag
                    print('EDGE_HALFSTEP_RING_END '+json.dumps(dict(remaining=diag['volume'],steps=len(lp),quality=diag['q'])),flush=True)
                    if guards['allElementsWithinGuard'] and no_worse(diag['q'],baseline) and diag['maxDeviation']<=.035:
                        return repaired,info
                if vol['unresolvedCount']<=36 and penalty(q)<penalty(current):
                    key=(penalty(q),vol['unresolvedCount'])
                    if improved is None or key<improved[0]:improved=(key,q,y,nodes)
        if improved is None:break
        _,current,x,changed=improved
        moves.update(int(i) for i in changed)
    return x,info
wide=items/'wide-ninety/targets.json'
assert sha(wide)=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
p90={p['elev']:p for p in read(wide)['poses']}
seed=saved[-1]
assert points[-1]==52.75 and np.array_equal(seed[fixed],pins(ps[62]))
regional=read(items/'certified/regional-strain-history.json')
probe_tets=[47641,77587,6643,31316,61723,75873,77842]
def audit_static(position,pose):
    vv=report(position)
    J=np.linalg.det(F(position))
    deviations=np.linalg.norm(position-seed,axis=1)
    vv.update(deformationP95Mm=float(np.quantile(deviations,.95)),
              fixedErrorMm=float(np.linalg.norm(position[fixed]-pins(pose),axis=1).max()),
              probeDeterminants={str(i):float(J[i]) for i in probe_tets},
              volumeOutliersSurface=int((((J<.95)|(J>1.05)) & (solid.tets<n).any(1)).sum()))
    if vv['nonpositive']==0 and vv['outsideFloat32']<=2000:
        bc=contact.scan(position,pose)[0]
        vv['sampledBones']=bc
    return vv
def advect_helpers(pose,near):
    # Move the temporary anti-fold anchors with their neighboring free
    # tissue. Unlike freezing them or releasing them all, this changes
    # the direction in which the shoulder field initiates the large bend.
    target=near[lock].copy()
    target[lock_attach_idx]=pins(pose)
    for idx,verts in [(lock_patch_idx,patch),(new_patch_idx,new_patch)]:
        ring=np.flatnonzero(np.isin(local.tets,verts).any(1))
        nv=np.setdiff1d(np.unique(local.tets[ring]),lock)
        X=seed[nv];Y=near[nv];xm=X.mean(0);ym=Y.mean(0)
        U,_,Vt=np.linalg.svd((X-xm).T@(Y-ym))
        U[:,-1]*=np.linalg.det(U@Vt)
        target[idx]=(seed[verts]-xm)@(U@Vt)+ym
    return target
prior=read(items/'high-control/large-angle-diagnostics.json')
assert prior['seedDegree']==52.75 and prior['seedSha256']==sha(ring_path) and prior['rigSha256']==sha(wide)
assert len(prior['rows'])==12 and prior['acceptedForRelease'] is False
def project_bulk(initial,model,mode):
    x=initial.copy();t=model.tets
    inv=model.inverse
    grad=np.concatenate((-inv.sum(1)[:,None,:],inv),axis=1)
    free=(model.free[:,None]*3+np.arange(3)).ravel()
    dof=t[:,:,None]*3+np.arange(3)
    row=np.broadcast_to(np.arange(len(t))[:,None,None],dof.shape)
    history=[]
    def rank(J):
        o=np.abs(J-1.)
        q=np.maximum(o-.049,0.)
        return float(np.sqrt(np.dot(q,q))+2.*q.max())
    for k in range(20):
        D=F(x);J=np.linalg.det(D)
        if J.min()<=0 or not bad(J):break
        M=np.stack((np.cross(D[:,:,1],D[:,:,2]),np.cross(D[:,:,2],D[:,:,0]),np.cross(D[:,:,0],D[:,:,1])),axis=2)
        d=grad@M.transpose(0,2,1)
        error=np.abs(J-1.)
        importance=np.where(error>.047,1.,.3)
        if mode=='worstWeighted':importance*=1.+4.*np.clip((error-.05)/.15,0.,1.)
        mat=coo_matrix(((importance[:,None,None]*d).ravel(),(row.ravel(),dof.ravel())),
                       shape=(len(t),x.size)).tocsr()[:,free]
        g=(np.clip(J,.969,1.031)-J)*importance
        # Restrain displacement at visible vertices rather than allowing a
        # bulk-only solver to collapse one neighboring skin region.
        ridge=np.repeat(np.where(model.free<n,.75,.25),3)
        A=vstack((mat,diags(ridge)),format='csr')
        step=lsmr(A,np.r_[g,np.zeros(len(ridge))],atol=2e-5,btol=2e-5,maxiter=120)[0].reshape(-1,3)
        if not np.isfinite(step).all():break
        step*=np.minimum(1.,.055/np.maximum(np.linalg.norm(step,axis=1),1e-20))[:,None]
        trials=[]
        for rate in (1.,.5,.25,.125):
            y=x.copy();y[model.free]+=rate*step
            if np.linalg.norm(y-initial,axis=1).max()>.30:continue
            yy=np.linalg.det(F(y))
            if yy.min()<=0 or rank(yy)>=rank(J):continue
            trials.append((rank(yy),int(bad(yy)),float(yy.min()),float(yy.max()),y))
        if not trials:break
        val,failed,lo,hi,x=min(trials,key=lambda z:z[:2])
        history.append(dict(iteration=k,merit=val,remaining=failed,lower=lo,upper=hi))
    assert np.array_equal(x[model.fixed],initial[model.fixed])
    return x,history
history=read(items/'tapered/wide-study.json')
assert history['lastDegree']==52.75 and not history['rows'][0]['accepted']
assert history['inheritedShapeSha256']==sha(src)
def divergence_predict(x,pose,feedback):
    # Solve for real prescribed pin velocities and a nearly isochoric
    # free velocity field together, rather than repairing a fully moved pose.
    t=local.tets; inv=local.inverse
    samples=np.array(x,dtype=float)[t]
    A=(samples[:,1:]-samples[:,:1]).transpose(0,2,1)@inv
    J=np.linalg.det(A)
    assert J.min()>0
    grad=np.concatenate((-inv.sum(1)[:,None,:],inv),axis=1)
    dlog=grad@np.linalg.inv(A)
    target=x[lock].copy()
    target[lock_attach_idx]=pins(pose)
    prescribed=target-x[lock]
    based=local.predict_boundary(x,target)
    fx=(local.free[:,None]*3+np.arange(3)).ravel()
    kx=(lock[:,None]*3+np.arange(3)).ravel()
    xyz=t[:,:,None]*3+np.arange(3)
    row=np.broadcast_to(np.arange(len(t))[:,None,None],xyz.shape)
    K=coo_matrix((dlog.ravel(),(row.ravel(),xyz.ravel())),shape=(len(t),x.size)).tocsr()
    B=K[:,fx]
    rhs=-K[:,kx]@prescribed.ravel()-feedback*np.log(J)
    # The graph ties neighboring velocity to the baseline transport, not to
    # the rest shape. It distributes shrinkage correction over local tissue.
    e=np.concatenate([t[:,[i,j]] for i in range(4) for j in range(i+1,4)])
    edges=np.unique(np.sort(e,axis=1),axis=0)
    ids=np.repeat(np.arange(len(edges)),2)
    xyz0=edges.ravel()
    rate=1/np.sqrt(np.maximum(np.linalg.norm(rest[edges[:,0]]-rest[edges[:,1]],axis=1),.3))
    G=coo_matrix((np.repeat(rate,2)*np.tile([-1.,1.],len(rate)),(ids,xyz0)),
             shape=(len(edges),len(x))).tocsr()[:,local.free]
    from scipy.sparse import kron
    S=kron(G,eye(3),format='csr')
    hist=[]
    v0=(based[local.free]-x[local.free]).ravel()
    weights=np.where(np.abs(J-1.)>.038,1.4,1.)
    R=diags(np.repeat(np.where(local.free<n,.40,.20),3))
    M=vstack((diags(weights)@B,R,.35*S),format='csr')
    g=np.r_[weights*(rhs-B@v0),np.zeros(R.shape[0]+S.shape[0])]
    sol=lsmr(M,g,damp=.04,atol=2e-6,btol=2e-6,maxiter=280)
    d=sol[0].reshape(-1,3)
    d*=np.minimum(1.,.020/np.maximum(np.linalg.norm(d,axis=1),1e-20))[:,None]
    y=based.copy();y[local.free]+=d
    assert np.array_equal(y[fixed],pins(pose))
    return y,based,dict(iterations=int(sol[2]),normalResidual=float(sol[4]),maxDeltaMm=float(np.linalg.norm(d,axis=1).max()))





# Move only vertices near the target region and explicitly hold the
# highest-strain shoulder cells. Keep a fraction of the exact control's
# available J slack on both adjacent intervals, rather than trading one
# failing region for another.
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack
t=solid.tets
grad=np.concatenate((-solid.inverse.sum(1)[:,None,:],solid.inverse),axis=1)
def js(x,ids):
    A=solid.edges(x)[ids]@solid.inverse[ids]
    val=np.linalg.det(A)
    g=grad[ids]@np.linalg.inv(A)
    return val,g*val[:,None,None]
def rounded(x):return x.astype('f4').astype(float)
def sweep(a,b):
    return len(certify(F(a),F(b))['unresolvedIds'])
rows=[]
for degree in [48.5,49.5,50.5,51.5,52.25,52.75]:
    k=points.index(degree)
    a,b=[x.astype('f8') for x in saved[k-1:k+1]]
    nxt=saved[k+1].astype('f8') if k+1<len(saved) else None
    degrees=points[k-1:k+2]
    assert sweep(a,b)==0 and (nxt is None or sweep(b,nxt)==0)
    future=ps[round((degree-45)*8)+1] if nxt is None else None
    if future is not None:
        forecast,_,_=divergence_predict(b,future,.18)
        future_base=sweep(b,forecast)
    signs=np.linalg.svd(F(b),compute_uv=False)
    extreme=(signs[:,2]<.24)|(signs[:,0]>4.)
    held=np.union1d(lock,np.unique(t[extreme]))
    q0=quality(b)
    j=np.linalg.det(F(b))
    near=np.abs(j-1)>.045
    target=np.flatnonzero(near)
    target=target[np.argsort(np.abs(j[target]-1))[-256:]]
    free=np.setdiff1d(np.unique(t[target]),held)
    if not len(free):continue
    active=np.flatnonzero(np.isin(t,free).any(1))
    rank=np.full(len(b),-1,dtype=int);rank[free]=np.arange(len(free))
    cols=rank[t[active]][:,:,None]*3+np.arange(3)
    take=np.broadcast_to(rank[t[active]][:,:,None]>=0,cols.shape)
    rr=np.broadcast_to(np.arange(len(active))[:,None,None],cols.shape)
    def matrix(w):return coo_matrix((w[take],(rr[take],cols[take])),shape=(len(active),3*len(free))).tocsr()
    active_target=np.isin(active,target)
    jb,d=js(rounded(b),active)
    M=matrix(d)
    direction=np.sign(jb-1)
    cost=np.asarray(M.T@(direction*active_target)).ravel()
    constraints=[];rhs=[]
    for end in ([a,nxt] if nxt is not None else [a]):
        for alpha in (.25,.5,.75,1.):
            J,G=js((1-alpha)*rounded(end)+alpha*rounded(b),active)
            assert J.min()>=.95 and J.max()<=1.05
            m=matrix(alpha*G)
            constraints.extend([m,-m])
            rhs.extend([.65*(1.05-J),.65*(J-.95)])
    fit=linprog(cost,A_ub=vstack(constraints,format='csr'),b_ub=np.concatenate(rhs),
        bounds=(-.002,.002),method='highs',options={'time_limit':90.})
    if not fit.success:
        print('SELECTIVE_KNOT_INFEASIBLE '+json.dumps(dict(degrees=degrees,free=len(free),message=fit.message)),flush=True)
        continue
    for frac in [1.,.5,.25,.125]:
        z=b.copy();z[free]+=frac*fit.x.reshape(-1,3)
        assert np.array_equal(b[held],z[held])
        J=np.linalg.det(F(z));q=quality(z)
        checks=[sweep(a,z)]+([sweep(z,nxt)] if nxt is not None else [])
        projected=None
        if future is not None and not any(checks):
            y,_,_=divergence_predict(z,future,.18)
            projected=sweep(z,y)
        qOK=(q['spreadScore']<=q0['spreadScore']+1e-10 and q['shoulderWorstCompression']>=q0['shoulderWorstCompression']-1e-10
              and q['shoulderWorstStretch']<=q0['shoulderWorstStretch']+1e-10 and q['wholeExtremeTets']<=q0['wholeExtremeTets'])
        near1=int((np.abs(J-1)>.045).sum())
        e0=float(np.linalg.norm(np.maximum(np.abs(j-1)-.042,0)))
        e1=float(np.linalg.norm(np.maximum(np.abs(J-1)-.042,0)))
        keep=not any(checks) and near1<int(near.sum()) and e1<e0 and qOK and (future is None or projected<future_base)
        row=dict(degrees=degrees,frac=frac,free=len(free),held=len(held),tetsConstrained=len(active),
                 nearBefore=int(near.sum()),nearAfter=near1,lossBefore=e0,lossAfter=e1,qualityBefore=q0,qualityAfter=q,
                 sweptFails=checks,qualityPass=qOK,candidate=keep,
                 futureTarget=future['elev'] if future is not None else None,
                 futureControlFails=future_base if future is not None else None,futureProjectedFails=projected)
        rows.append(row);print('SELECTIVE_KNOT_HEADROOM '+json.dumps(row),flush=True)
        if keep:
            fn=area/f'selective-knot-{degree}-{frac}.npz'
            np.savez_compressed(fn,angles=degrees,nodes=np.stack([a,z]+([nxt] if nxt is not None else [])),faces=faces)
            print('SELECTIVE_KNOT_CANDIDATE '+json.dumps(dict(file=fn.name,sha256=sha(fn),
               pendingIndependentContactSelfAndVisual=True,releaseEligible=False)),flush=True)
(area/'selective-knot-headroom.json').write_text(json.dumps(dict(rows=rows,gridSha256=grid_sha,inputSha256=sha(ring_path),
    releaseEligible=False),indent=2)+'\n')
