"""Source-constrained global quadratic/ADMM proposal for posterior deltoid
high135. Start exclusively from independently checked adaptive endpoint.
Separate immutable original anatomical owner and source pin rules.
Use actual foreground guide and source witnesses as soft observations,
not a clinical coverage mandate. Tetra material projections, bounded
node displacement and local bone/neighbor halfspaces; the nonlinear,
independent full surface/owner/contact/actual display gates remain.
"""
from pathlib import Path
import sys,os,numpy as np,json,time,hashlib
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.ndimage import map_coordinates
# Reuse only verified geometry setup, not the preceding LP optimization.
s=Path('research/20261231-1930/deltpost-adaptive1930.py').read_text()
s=s[:s.index("tm=load('tm'")].replace("tag=seed+'-adaptive1930'","tag=seed+'-bonepath2030'")

# Temporary silhouette-retention nodes are NOT source anatomical owners.
# Separate guide-only candidate keeps true humeral supports rigid, and
# validates every actual view; do not alter the original reference.
if os.environ.get('QUAD_OWNER_ONLY','0')=='1':s=s.replace('fixed=np.union1d(ownerFixed,tempFixed)','fixed=ownerFixed.copy()')
# For a larger trust box, explicitly expand the dense guard candidate
# AABB broad reserve rather than using the earlier small-step 4 mm.
broad=str(float(os.environ.get('QUAD_BROAD','4')))
s=s.replace(".replace('middle-','deltpost-')",".replace('middle-','deltpost-').replace('w0.max(0)+4<low','w0.max(0)+"+broad+"<low').replace('w0.min(0)-4>high','w0.min(0)-"+broad+">high')")
exec(compile(s,'source-guard-prep','exec'))
s2=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s2[s2.index('def proj('):s2.index('g.metrics=met')])
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
Y0=Y.copy();N=len(Y0);fixed0=fixed.copy();coarseSource=c.copy()
trust=float(os.environ.get('QUAD_TRUST','1.20'));assert float(os.environ.get('QUAD_BROAD','4'))>=np.sqrt(3)*trust;strength=float(os.environ.get('QUAD_STRENGTH','.35'));iterations=int(os.environ.get('QUAD_ITERS','240'));nactive=int(os.environ.get('QUAD_ACTIVE','500'));nearMode=os.environ.get('QUAD_NEAR','all');guideMode=os.environ.get('QUAD_GUIDE','prior');margin=float(os.environ.get('QUAD_MARGIN','.015'));repairMode=os.environ.get('QUAD_REPAIR','0')=='1';tag=os.environ.get('QUAD_TAG',seed+f'-quad2000-{nearMode}-{guideMode}-t{trust:g}-w{strength:g}-m{margin:g}'+('-repair'if repairMode else ''))
# W maps nodes to original/source-conforming sample coordinates.
def matrix(j,w):
 return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),j.shape[1]),j.ravel())),shape=(len(j),N)).tocsr()
def cap(v,lim):
 return v*np.minimum(1.,lim/np.maximum(np.linalg.norm(v,axis=1),1e-12))[:,None]
P=np.einsum('ij,ijk->ik',screen.w,Y0[screen.j]);dv=np.zeros_like(P);nv=np.zeros(len(P));viewrows=[]
for yaw,c,u,v,sc,ct,D0,gx,gy in screen.views:
 rel=P-ct;x=c['w']/2+rel@u*sc-.5;y=c['h']/2-rel@v*sc-.5
 xi=np.floor(x).astype(int);yi=np.floor(y).astype(int);fx=x-xi;fy=y-yi
 d=map_coordinates(D0,np.array([y,x]),order=1,prefilter=False,mode='nearest');ex=np.maximum(d-1.,0)/sc
 dx=(1-fy)*(D0[yi,xi+1]-D0[yi,xi])+fy*(D0[yi+1,xi+1]-D0[yi+1,xi])
 dy=(1-fx)*(D0[yi+1,xi]-D0[yi,xi])+fx*(D0[yi+1,xi+1]-D0[yi,xi+1])
 grad=dx[:,None]*u-dy[:,None]*v;hit=ex>0;dv[hit]-=ex[hit,None]*grad[hit];nv+=hit
 viewrows.append(dict(yaw=yaw,outerPoints=int(hit.sum()),maxDistanceMm=float(ex.max(initial=0))))
hit=nv>0;v0=cap(dv[hit]/nv[hit,None],8.0);Jt=[screen.j[hit]];Wt=[screen.w[hit]];Tt=[P[hit]+v0];Mt=[screen.mass[hit]*2.5]
# Same source-domain witness positions; latest actual unresolved
# exposure can be emphasized rather than continuing obsolete pixels.
if guideMode in ('latest','bonepath'):
 rr=json.load(gzip.open('research/20261231-2000/visible-bone-witness2000.json.gz','rt'));WW=rr['witnesses'];originalWeights=np.fromfile(R/'reference'/rf['weights']['name'],'<f4');par=np.fromfile(Path('../grid1500/deltoid-raw')/'v60DeltPost-parent.bin','<u4')
 for yaw,c,u,v,sc,ct,*_ in screen.views:
  rows=[r for r in WW if r['yaw']==yaw]
  if not rows:continue
  pts=np.array([r['sourcePointMm']for r in rows]);j,w0=g.weights(pts,lo,n,h);targetPix=np.array([r['pixel']for r in rows],float)+.5
  V0=np.einsum('ij,ijk->ik',w0,Y0[j]);rel=V0-ct;pix=np.c_[c['w']/2+rel@u*sc,c['h']/2-rel@v*sc];e=(targetPix-pix)/sc
  dv=cap(e[:,0,None]*u-e[:,1,None]*v,10.0);skinWt=np.array([np.asarray(r['sourceBary'])@originalWeights[par[F[r['sourceParent']]]]for r in rows]);m0=np.where((skinWt>=.4)&(skinWt<.85),3.,1.);m0*=900./m0.sum()
  Jt.append(j);Wt.append(w0);Tt.append(V0+dv);Mt.append(m0)
else:
 for yaw,c,u,v,sc,ct,j,w0,targetPix in coverage.views:
  V0=np.einsum('ij,ijk->ik',w0,Y0[j]);rel=V0-ct;pix=np.c_[c['w']/2+rel@u*sc,c['h']/2-rel@v*sc];e=(targetPix-pix)/sc
  dv=cap(e[:,0,None]*u-e[:,1,None]*v,8.0);Jt.append(j);Wt.append(w0);Tt.append(V0+dv);Mt.append(np.full(len(j),500./len(j)))
# Pointwise source guide independently clipped along contiguous sampled
# bone-clear paths from this exact starting field. This is a target,
# never accepted geometry. Its large difference demonstrates room for
# a regional material solve instead of repeated pixel-only corrections.
pathTargetCount=0;pathMeta=None
if guideMode=='bonepath':
 fp=Path(os.environ['QUAD_PATH_TARGET']);zpath=np.load(fp);pathMeta=json.load(open(fp.with_suffix('.json')))
 assert pathMeta['seed']==seed and pathMeta['fieldSHA']==H(Y0.tobytes()) and pathMeta['targetSHA']==H(zpath['target'].tobytes())
 Xpath=zpath['source'];assert len(Xpath)==len(X)+len(coarseSource) and np.array_equal(Xpath[:len(X)],X)and np.array_equal(Xpath[len(X):],coarseSource)
 jpath,wpath=g.weights(Xpath,lo,n,h);Ppath=np.einsum('ij,ijk->ik',wpath,Y0[jpath]);assert np.max(np.abs(Ppath-zpath['reference']))<1e-10
 dv=cap((zpath['target']-Ppath)*float(os.environ.get('QUAD_PATH_FRACTION','1.0')),float(os.environ.get('QUAD_PATH_CAP','16.0')))
 dmt=np.r_[mass*3.,np.full(len(coarseSource),500./len(coarseSource))];boost=float(os.environ.get('QUAD_PATH_WEIGHT','1.'))
 Jt.append(jpath);Wt.append(wpath);Tt.append(Ppath+dv);Mt.append(dmt*boost);pathTargetCount=len(Xpath)
 print('bone-aware path rows',pathTargetCount,'RMS guide start',pathMeta['overallRawStartRMSMm'],'clipped target',pathMeta['overallRawTargetRMSMm'],flush=True)
# Existing source-separated muscle contacts are already rejected for
# release. Soft separating targets attempt to reduce them, without
# permitting ANY new exact source-separated pairs at acceptance.
contactGuide=float(os.environ.get('QUAD_CONTACT_GUIDE','0'));contactTargetRows=0
if contactGuide>0:
 for neigh in neighbors:
  V0=np.einsum('ij,ijk->ik',neigh.w,Y0[neigh.j]);a=V0[neigh.ix];b=neigh.B;ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);nn=np.linalg.norm(ax,axis=2);valid=nn>1e-13;ax/=np.maximum(nn[:,:,None],1e-13)
  ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);r=np.arange(len(a));val=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);k0=val.argmin(1);depth=val[r,k0];K=ax.shape[1];direc=ax[r,k0%K]*np.where(k0<K,1.,-1.)[:,None];sel=np.flatnonzero(depth>0);dv=-direc[sel]*np.minimum(depth[sel]+.10,1.5)[:,None]
  accum=np.zeros_like(V0);count=np.zeros(len(V0))
  np.add.at(accum,neigh.ix[sel].ravel(),np.repeat(dv,3,axis=0));np.add.at(count,neigh.ix[sel].ravel(),1.)
  hit=count>0
  if hit.any():
   Jt.append(neigh.j[hit]);Wt.append(neigh.w[hit]);Tt.append(V0[hit]+accum[hit]/count[hit,None]);Mt.append(np.full(hit.sum(),contactGuide/hit.sum()));contactTargetRows+=int(hit.sum())
 print('soft existing-contact target rows',contactTargetRows,flush=True)
# Keep the rest of raw surface modestly tethered to prior checked shape.
Jt.append(jraw);Wt.append(wraw);Tt.append(pos(Y0)[:nraw]);Mt.append(mass*.15)
jt=np.concatenate(Jt);wt=np.concatenate(Wt);targetPoint=np.concatenate(Tt);massPoint=np.concatenate(Mt);W=matrix(jt,wt)
L=W.T@diags(massPoint)@W;rhsGuide=W.T@(massPoint[:,None]*targetPoint)
gradient=W.T@(massPoint[:,None]*(W@Y0-targetPoint))
gn=np.linalg.norm(gradient,axis=1);gn[fixed0]=0
order=np.argsort(-gn,kind='stable');pick=order[:min(nactive,int((gn>1e-12).sum()))];active=np.zeros(N,bool);active[pick]=True
nb=np.unique(np.r_[ia[(active[ia]|active[ib]).any(1)].ravel(),ib[(active[ia]|active[ib]).any(1)].ravel()]);active[nb]=True;active[fixed0]=False
free=np.flatnonzero(active);fixed=np.flatnonzero(~active);m.localCols=(free[:,None]*3+np.arange(3)).ravel()
print('quad target rows',len(jt),'active',len(free),'view',viewrows,flush=True)
# Bone halfspaces: conservative linearization at independently checked
# seed, with stricter .09 mm optimization reserve. Include actual dense
# source samples and adaptive source witnesses; exact full test afterward.
def nop(*_):pass
denseInit=denseGuard.setup(Y0,trust,nop);print('dense set ready',[(x['bone'],x['guardPoints'])for x in denseInit],flush=True)
Jb=[];Wb=[];Nb=[];Bb=[];Sb=[];bweights=[]
def append_guard(j,w,n,lower,label):
 assert len(j)==len(w)==len(n)==len(lower)
 if not len(j):return
 Jb.append(j);Wb.append(w);Nb.append(n);Bb.append(lower);Sb.append(label);bweights.append(len(j))
def bone_planes(b,j,w,res,force=False):
 P0=np.einsum('ij,ijk->ik',w,Y0[j]);Q0=b.back(P0);d,f,bc,flag=b.query(Q0);assert not np.any((flag!=0)&(np.abs(d)>1e-6))
 slack=d+res+float(os.environ.get('QUAD_BONE_MARGIN','.09'))
 sel=np.flatnonzero((flag==0)&(np.abs(d)>1e-8)&((slack<np.sqrt(3)*trust+.04)|force))
 if not len(sel):return
 near=np.einsum('ij,ijk->ik',bc[sel],b.V[b.F[f[sel]]]);r=Q0[sel]-near;dd=b.rot.apply(r/np.maximum(np.linalg.norm(r,axis=1)[:,None],1e-15)*np.sign(d[sel,None]));lo=np.einsum('ij,ij->i',dd,P0[sel])-slack[sel]
 append_guard(j[sel],w[sel],dd,lo,b.b)
for bone0,j,w,res in denseGuard.current:bone_planes(bone0,j,w,res)
bone_planes(adaptive.b,adaptive.j,adaptive.w,adaptive.reserve,True)
print('bone planes',sum(bweights),'groups',list(zip(Sb,bweights)),flush=True)
# Near mixed parent pairs: existing parent intersections are excluded
# from new-separation planes, and independently counted afterward.
Jm=[];Wm=[];Nm=[];Bm=[]
def capture(cols,vals,slack):
 cols=np.asarray(cols,int).reshape(-1,3);vals=np.asarray(vals,float).reshape(-1,3);j=cols[:,0]//3
 assert np.array_equal(cols,3*j[:,None]+np.arange(3))
 dir0=vals.sum(0);nn=np.linalg.norm(dir0)
 if nn<1e-12:return
 n0=-dir0/nn;w0=(vals@dir0)/(nn*nn)
 assert np.max(np.abs(vals-w0[:,None]*dir0))<1e-8 and abs(w0.sum()-1)<1e-8
 P0=w0@Y0[j];Jm.append(j);Wm.append(w0);Nm.append(n0);Bm.append(float(n0@P0-slack/nn))
if nearMode=='all':nrec=nearGuard.constraints(Y0,trust,capture)
elif nearMode=='cut':
 exec(compile(Path('research/20261231-2000/source-contact-cuts2000.py').read_text(),'contact-cuts','exec'))
 cutSource=os.environ['QUAD_CUT_SOURCE'].split(',');nrec=witnessedCuts(Y0,trust,capture,cutSource);print('witness cuts',nrec,flush=True)
else:nrec=[]
if Jm:
 j=np.array(Jm);w=np.array(Wm);dd=np.array(Nm);b=np.array(Bm);append_guard(j,w,dd,b,'mixed')
print('mixed planes',len(Jm),'all',sum(bweights),'mode',nearMode,flush=True)
jb=np.concatenate(Jb);wb=np.concatenate(Wb);nb=np.concatenate(Nb);lower=np.concatenate(Bb);V=matrix(jb,wb)
# Deduplicate exact repeated constraints to reduce redundant stiffness,
# while preserving different normals and source support. Quantization
# is NOT used to drop constraints; retain all original planes.
rhoB=float(os.environ.get('QUAD_BONE_RHO','.28'));rhoMixed=float(os.environ.get('QUAD_MIXED_RHO',str(rhoB)));rhoRows=np.concatenate([np.full(n0,rhoMixed if name=='mixed'else rhoB)for name,n0 in zip(Sb,bweights)]);assert len(rhoRows)==len(jb);rhoT=.12;mu=1e-6

# Do not project immutable tets whose nodes are all outside the active region.
# Their exact prior material field cannot change.
actT=(active[ia]|active[ib]).any(1);iap=ia[actT];ibp=ib[actT];K0=graph(iap,ibp,N);aa=iap.ravel();bb=ibp.ravel();rhoM=float(os.environ.get('QUAD_MATERIAL_RHO','1.'));rhoGuide=float(os.environ.get('QUAD_POLAR_RHO','0'));polarSHA=None;polarRHS=np.zeros_like(Y0)
if rhoGuide>0:
 zp=np.load(os.environ['QUAD_POLAR_GUIDE']);assert np.array_equal(zp['lo'],lo)and np.array_equal(zp['n'],n)and float(zp['step'])==h and np.array_equal(zp['pinHumerus'],ownerFixed);Jideal=zp['idealJacobian'];polarSHA=H(Jideal.tobytes());assert len(Jideal)==len(ia)and ar.met(Jideal)['badTets']==0
 tg=Jideal[actT].transpose(0,2,1).reshape(-1,3)*h;polarRHS=np.stack([np.bincount(bb,weights=tg[:,i],minlength=N)-np.bincount(aa,weights=tg[:,i],minlength=N)for i in range(3)],1)
 print('polar differential guide',polarSHA,'rho',rhoGuide,flush=True)
Hmat=(rhoM+rhoGuide)*K0+strength*L+(V.T@diags(rhoRows)@V)+diags(np.full(N,rhoT+mu))
fac=splu(Hmat[free][:,free].tocsc());fixedTerm=Hmat[free][:,fixed]@Y0[fixed];B0=strength*rhsGuide+mu*Y0+rhoGuide*polarRHS
# Nonlinear projection, stricter candidate margin [0.515,1.985] then
# enforce reference monotonicity with convex contraction to rotation.
def projMat(Z):
 u,s,v=np.linalg.svd(Z,full_matrices=False);neg=np.linalg.det(u@v)<0;u[neg,:,-1]*=-1
 L0=np.log(.5+margin);U0=np.log(2.-margin);zz=np.log(np.clip(s,.5+margin,2.-margin));sets=[(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
 for _ in range(10):
  for ids in sets:
   q=zz[:,ids].sum(1);zz[:,ids]+=(np.clip(q,L0,U0)-q)[:,None]/len(ids)
 factor=np.ones(len(zz))
 for ids in sets:
  q=zz[:,ids].sum(1);a0=np.ones_like(q);np.divide(U0,q,out=a0,where=q>U0);b0=np.ones_like(q);np.divide(L0,q,out=b0,where=q<L0);factor=np.minimum(factor,np.minimum(a0,b0))
 zz*=factor[:,None];C0=(u*np.exp(zz)[:,None,:])@v
 M=T.T@C0;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.03-ev)/np.maximum(1-ev,1e-12),0,1)
 return C0*(1-k[:,None,None])+T*k[:,None,None]
def projHalf(q):
 slack=np.einsum('ij,ij->i',q,nb)-lower;return q+np.maximum(-slack,0)[:,None]*nb
def projTrust(q):return Y0+np.clip(q-Y0,-trust,trust)
def maxViolation(U):
 q=V@U;d=np.einsum('ij,ij->i',q,nb)-lower
 return float(max(0.,-d.min(initial=0))),int((d<-1e-6).sum())
def material(U):
 z=g.J(U,ia,ib,h);q=ar.met(z);a=T.T@z;ev=np.linalg.eigvalsh((a+a.transpose(0,2,1))*.5)[:,0];q.update(monoBad=int((ev<.012).sum()),monoMin=float(ev.min()));return q
best=Y0.copy();initial=metrics(Y0);bestq=initial;hist=[];start=time.time();U=Y0.copy();Zm=np.zeros((len(iap),3,3));Zb=np.zeros((len(jb),3));Zt=np.zeros_like(U)
def score(q):return q['screen']['loss']+0.15*q['coverage']['loss']+(200*q['contactProxyLoss'] if contactGuide>0 else 0)
# Finite dense guards are necessary but not full surface proof.
def check(U0):
 q=material(U0)
 if q['badTets']or q['monoBad']:return None,q
 mv,nv=maxViolation(U0)
 if nearMode in ('all','cut') and mv>float(os.environ.get('QUAD_HALF_LIMIT','.0002')):return None,{**q,'maximumHalfspaceViolationMm':mv,'halfspaceViolations':nv}
 v=metrics(U0);v['denseStep']=denseGuard.check(U0);v['maximumHalfspaceViolationMm']=mv;v['halfspaceViolations']=nv;v['maxNodeDeltaMm']=float(np.max(np.abs(U0-Y0)))
 ok=good(v)and not(v['denseStep']['bad']or v['denseStep']['unresolved'])and v['adaptive']['maxExtraMm']<.1 and v['coverage']['loss']<=initial['coverage']['loss']*1.002 and all(x['loss']<=y['loss']*1.01+1e-7 for x,y in zip(v['screen']['views'],initial['screen']['views']))
 return (v if ok else None),dict(material=v['material'],bad=v['bad'],newVsChart=v['newVsChart'],dense=v['denseStep'],screenLoss=v['screen']['loss'],coverageLoss=v['coverage']['loss'],adaptive=v['adaptive'],maximumHalfspaceViolationMm=mv)
exec(compile(Path('research/20261231-2000/rollback-proposal2000.py').read_text(),'rollback-proposal','exec'))
def checkpoint(U,q,it):
 p=(pos(U)[:nraw]*S).astype('<f4');assert np.array_equal(p[C],t.target[C]);f=D/(tag+'-checkpoint.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=U,referenceRotation=T,position=p,pinHumerus=ownerFixed,pinTrunk=np.empty(0,int));(D/(tag+'-checkpoint.json')).write_text(json.dumps(dict(it=it,scope='finite numerical screen only; exact independent gates pending',fieldSHA=H(U.tobytes()),screen=q['screen'],coverage=q['coverage'],releaseReady=False),indent=2))
for it in range(1,iterations+1):
 A=g.J(U,iap,ibp,h);Cmat=projMat(A+Zm);T0=(Cmat-Zm).transpose(0,2,1).reshape(-1,3)*h
 Z=V@U;Q=projHalf(Z+Zb);QT=projTrust(U+Zt)
 rhs=rhoM*np.stack([np.bincount(bb,weights=T0[:,i],minlength=N)-np.bincount(aa,weights=T0[:,i],minlength=N)for i in range(3)],1)+B0+(V.T@(rhoRows[:,None]*(Q-Zb)))+rhoT*(QT-Zt)
 U[free]=fac.solve(rhs[free]-fixedTerm);U[fixed]=Y0[fixed]
 A=g.J(U,iap,ibp,h);Zm+=A-Cmat;Z=V@U;Zb+=Z-Q;Zt+=U-QT
 if it%50==0 or it==iterations:
  qm=material(U);mv,nv=maxViolation(U);sv=screen.metric(U)['loss'];cv=coverage.metric(U)['loss'];row=dict(it=it,rawMaterial=qm,rawHalfspaceViolationMm=mv,rawHalfspaceViolations=nv,rawScreen=sv,rawCoverage=cv,rawDeltaMm=float(np.abs(U-Y0).max()),trials=[])
  # Interpolation from VERIFIED seed only, then whole gate rechecked.
  # Backtracking nonconvex material is not assumed valid.
  for alpha in [1.,.98,.95,.90,.85,.75,.65,.55,.45,.35,.25,.15,.10,.05,.025]:
   S0=Y0+alpha*(U-Y0);S0[fixed]=Y0[fixed]
   if np.abs(S0-Y0).max()>trust+1e-8:continue
   q0=material(S0)
   if q0['badTets']or q0['monoBad']:row['trials'].append(dict(alpha=alpha,materialBad=q0['badTets'],monoBad=q0['monoBad']));continue
   if screen.metric(S0)['loss']>=bestq['screen']['loss']-1e-7:continue
   v,info=check(S0);row['trials'].append(dict(alpha=alpha,detail=info))
   if v is not None and score(v)<score(bestq):
    best=S0.copy();bestq=v;checkpoint(best,bestq,it);print('accepted numerical diagnostic',it,alpha,score(v),v['screen']['loss'],v['coverage']['loss'],flush=True);break
  if repairMode and it%200==0 and qm['badTets']<80:
   U0,repair=repairProposal(U);row['repair']=repair
   if U0 is not None and screen.metric(U0)['loss']<bestq['screen']['loss']-1e-7:
    v,info=check(U0);row['repairCheck']=info
    if v is not None and score(v)<score(bestq):
     best=U0.copy();bestq=v;checkpoint(best,bestq,it);print('accepted repaired numerical proposal',it,score(v),v['screen']['loss'],v['coverage']['loss'],flush=True)
  row['bestScreen']=bestq['screen']['loss'];row['bestCoverage']=bestq['coverage']['loss'];hist.append(row);print('quad',it,'matbad',qm['badTets'],'mono',qm['monoBad'],'half',round(mv,6),'rawscreen',round(sv,3),'best',round(bestq['screen']['loss'],3),'sec',round(time.time()-start),flush=True)
  if time.time()-start>float(os.environ.get('QUAD_BUDGET','420')):break
q=material(best);assert q['badTets']==q['monoBad']==0 and np.array_equal(best[fixed0],Y0[fixed0]);p=(pos(best)[:nraw]*S).astype('<f4');assert np.array_equal(p[C],t.target[C]);out=D/(tag+'.npz');np.savez_compressed(out,lo=lo,n=n,step=h,field=best,referenceRotation=T,position=p,pinHumerus=ownerFixed,pinTrunk=np.empty(0,int));meta=dict(scope=__doc__,seed=seed,tag=tag,repairMode=repairMode,trustMm=trust,strength=strength,internalProjectionMargin=margin,polarGuideSHA=polarSHA,polarRho=rhoGuide,nearMode=nearMode,guideMode=guideMode,boneOptimizationMargin=float(os.environ.get('QUAD_BONE_MARGIN','.09')),materialRho=rhoM,boneRho=rhoB,mixedRho=rhoMixed,activeNodes=len(free),targetRows=len(jt),trueOwnerOnly=os.environ.get('QUAD_OWNER_ONLY','0')=='1',pathTargetCount=pathTargetCount,pathTargetSHA=pathMeta.get('targetSHA')if pathMeta else None,contactTargetRows=contactTargetRows,contactGuide=contactGuide,boneAndMixedPlanes=len(jb),mixedPlaneCount=len(Jm),mixedCutRows=nrec,cutSource=os.environ.get('QUAD_CUT_SOURCE',''),initial=initial,final=bestq,history=hist,fieldSHA=H(best.tobytes()),positionSHA=H(p.tobytes()),fileSHA=H(out.read_bytes()),releaseReady=False)
(D/(tag+'.json')).write_text(json.dumps(meta,indent=2));print(tag,'DONE','screen',bestq['screen']['loss'],'coverage',bestq['coverage']['loss'],'fieldSame',np.array_equal(best,Y0),flush=True)
denseGuard.close()
for b in B:b.mesh.close()
