"""Fresh source-initialized diagnostic: adaptive separating planes, material
tangent constraints, forward and reciprocal near-bone guards, normal rim
targets. Probe-level improvement is not full decoded shape acceptance.
No previously rejected field is loaded; explicit soft native contour target, ring support. A temporary field is only for independent audits, never adopted without them."""
from pathlib import Path
import os
from scipy.sparse import hstack,vstack,eye,csr_matrix
from scipy.optimize import linprog
# Reuse audited source reconstruction and exact current triangle contact
# witness generation; replace the previous three-bone soft-only optimizer.
s=Path('research/20270101-1130/shared-contact-contour-dynamic1130.py').read_text()
s=s[:s.index('empty=coo_matrix((0,N))')]
s=s.replace("G=Path('../grid1130')","G=Path('../grid1800')").replace("tag='shared-contact-contour-dynamic1130'","tag='adaptive-visual-ring1800'")
start0=s.index("ix={x['id']")
end0=s.index('def sourceReserve',start0)
s=s[:start0]+'''ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']}
html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\\((\\[.*?\\])\\);',html).group(1));bn={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bn.update({x['id']:x['file']for x in mm});assert len(bn)==82
B=[];excludedBones=[]
# Screen all82. The pad includes maximum possible movement in this short
# diagnostic; final exact encoded audit independently checks all82.
for k,fn in bn.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);BV=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);rr=rig.get(k);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);Z=rot.apply(BV-br)+bp
 if np.any(Z.min(0)>ref.max(0)+12)or np.any(Z.max(0)<ref.min(0)-12):
  excludedBones.append(k);continue
 B.append((k,BV,BF,rot,bp,br,nd.Mesh(BV,BF)))
print('bone screening',len(B),len(excludedBones),[b[0]for b in B],flush=True)
'''+s[end0:]
s=s.replace('BV.min(0)-.5','BV.min(0)-5.0').replace('BV.max(0)+.5','BV.max(0)+5.0')
s=s.replace("d,_,_,fl,_=M.query(X,threads=3);return np.maximum(-d,0),(fl!=0)&(abs(d)>1e-6)","sel=((X>=BV.min(0)-1)&(X<=BV.max(0)+1)).all(1);r=np.zeros(len(X));u=np.zeros(len(X),bool);d,_,_,fl,_=M.query(X[sel],threads=3) if sel.any() else (np.empty(0),None,None,np.empty(0,int),None);r[sel]=np.maximum(-d,0);u[sel]=(fl!=0)&(abs(d)>1e-6);return r,u")

s=s.replace("tmp=G/'dynamic-stage'","tmp=G/'visual-ring-stage'")
# Remove old direct-rim pull in reused initial least-squares objective.
s=s.replace("rm=np.full(len(RX),180./len(RX))","rm=np.zeros(len(RX))")
# Add current source-coherent alternatives to exact dynamic guide function.
i=s.index('def muscleGuide(Y):',s.index('# Recompute current numerical chart'))
s=s[:i]+s[i:].replace("rows=[];ww=[];tt=[];mass=[]","rows=[];ww=[];tt=[];mass=[];planes=[]",1)
s=s.replace("for need,i,j,axis,plane in seen.values():\n    ids0=F0[i];source=X0[ids0];V=V0[ids0];d=",'''for need,i,j,axis,plane in seen.values():
    ids0=F0[i];source=X0[ids0];V=V0[ids0];U=SV[SF[j]].astype(float)/S;U0=SX[SF[j]].astype(float)/S;A0=rawX[rawF[pa[i]]];A0=np.c_[-(A0[:,0]+14),1.7/S+A0[:,2]-1341,A0[:,1]+72+.08/S];g0,ax0=sat(A0,U0);pref=frame(U)@frame(U0).T@ax0
    alt=axis if g0<=1e-8 else best_axis(V,U,pref);planes.append((source,axis,plane,alt,float((U@alt).min()-.05)))
    d=''')
s=s.replace("return rows,vstack(ww,format='csr')if ww else coo_matrix((0,N)).tocsr(),np.vstack(tt)if tt else np.empty((0,3)),np.concatenate(mass)if mass else np.empty(0)","return rows,planes")
exec(compile(s,'fresh-source-dynamic1800','exec'))
# Hard LP tangent and actual material gate are separate. No relaxation of
# singular-value, determinant, area, or monotonicity limits.
ss=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(ss[ss.index('def scalar('):ss.index('def evaluate(Y)')])
def frame(T):
 x=T[1]-T[0];x=x/np.linalg.norm(x);z=np.cross(x,T[2]-T[0]);z=z/np.linalg.norm(z);return np.stack([x,np.cross(z,x),z],axis=1)
def best_axis(T,U,pref):
 ea=T[[1,2,0]]-T;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);A=np.r_[na[None],nb[None],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];L=np.linalg.norm(A,axis=1);A=A[L>1e-12]/L[L>1e-12,None];A=np.r_[A,-A];A=np.r_[A[A@pref>=.7],pref[None]];return A[np.argmax((U@A.T).min(0)-(T@A.T).max(0))]
def sparse_vector(W0,grad):
 co=W0.tocoo();return coo_matrix(((co.data[:,None]*grad[co.row]).ravel(),(np.repeat(co.row,3),(co.col[:,None]*3+np.arange(3)).ravel())),shape=(W0.shape[0],3*N)).tocsr()
def choose(points,ex,valid,bins,kind):
 # one most adverse and one nearest guard per source bin; exact dense final
 # audits are independent. Keep passing guards strict in the linear step.
 seen={}
 for i in np.flatnonzero(valid):
  key=(kind[i] if kind is not None else 0,*bins[i],bool(ex[i]>.1))
  if key not in seen or ex[i]>ex[seen[key]]:seen[key]=i
 return np.array(list(seen.values()),int)
def all_bone_planes(Y,trust):
 rows=[];Ws=[];Gs=[];rhs=[];adverse=[];P=WS@Y
 for b,(res,unc)in zip(B,rs):
  sel,ex,bad,g=depth(P,b,res,unc)
  rows.append(dict(bone=b[0],direction='forward',samples=len(sel),adverse=int((ex>.1).sum()),uncertain=int(bad.sum()),maxExtra=float(ex.max(initial=0))))
  # Include safe near-surface witnesses, not only existing penetration.
  # depth() returns nonnegative penetration reserve difference: safe
  # exterior points have ex<=0, so select those within padded bone bbox.
  k,V,F,rot,bp,br,M=b;Z=rot.inv().apply(P[sel]-bp)+br;d,_,_,_,_=M.query(Z,threads=3);slack=-(d+res[sel])
  take=choose(XS[sel],slack,(~bad)&(d<trust+.25),sourceBins[sel],KS[sel])
  if len(take):Ws.append(WS[sel[take]]);Gs.append(-g[take]);rhs.extend(.1-slack[take]);adverse.extend(slack[take]>.1)
 for k,(X0,F0,W0,data)in recipData.items():
  V0=W0@Y;lower=V0.min(0)-trust-.5;upper=V0.max(0)+trust+.5
  with nd.Mesh(V0,F0)as M:
   for name,Q0,res,unc in data:
    i=np.flatnonzero(((Q0>=lower)&(Q0<=upper)).all(1))
    if not len(i):continue
    d,fi,bc,fl,_=M.query(Q0[i],threads=3);bad=((fl!=0)&(abs(d)>1e-6))|unc[i];ex=np.maximum(-d,0)-res[i];src=np.einsum('ij,ijk->ik',bc,X0[F0[fi]]);pt=np.einsum('ij,ijk->ik',bc,V0[F0[fi]]);v=Q0[i]-pt;L=np.linalg.norm(v,axis=1);g=v/np.maximum(L[:,None],1e-20)*np.sign(d)[:,None]
    rows.append(dict(bone=name,direction='reciprocal-'+k,samples=len(i),adverse=int((ex>.1).sum()),uncertain=int(bad.sum()),maxExtra=float(ex.max(initial=0))))
    slack=-(d+res[i]);take=choose(src,slack,(~bad)&(L>1e-10)&(d<trust+.25),np.floor(src/3).astype(int),None)
    if len(take):Ws.append(matrix(src[take]));Gs.append(g[take]);rhs.extend(.1-slack[take]);adverse.extend(slack[take]>.1)
 return rows,sparse_vector(vstack(Ws,format='csr'),np.vstack(Gs)),np.asarray(rhs),np.asarray(adverse,bool)
def rim_rows(Y):
 # Free rim: only normal signed distance to the original bone, not
 # tangential target positions. No requirement to cover source-far pixels.
 outW=[];outG=[];outB=[]
 for i,(key,(x,_))in enumerate(rim.items()):
  b=next((b for b in B if b[0]==key[1]),None)
  if b is None:continue
  k,V,F,rot,bp,br,M=b;X=x[None];W0=WR[i:i+1];Y0=W0@Y;Z=rot.inv().apply(Y0-bp)+br
  ds,_,_,fs,_=M.query(X);d,fi,bc,fl,_=M.query(Z)
  if fs[0] or fl[0] or abs(ds[0])>1.3 or d[0]<=2 or d[0]-ds[0]<=1:continue
  pt=np.einsum('ij,ijk->ik',bc,V[F[fi]]);v=Z-pt;g=rot.apply(v/np.maximum(np.linalg.norm(v,axis=1)[:,None],1e-20))*np.sign(d)[:,None]
  outW.append(W0);outG.append(g);outB.append(float(max(ds[0],.05)+.15-d[0]))
 return (sparse_vector(vstack(outW,format='csr'),np.vstack(outG)),np.array(outB))if outW else(csr_matrix((0,3*N)),np.empty(0))
def material_matrix(Y,active,trust):
 mark=np.zeros(N,bool);mark[active]=True;loc=np.full(N,-1,int);loc[active]=np.arange(len(active));aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));vals,GJ=scalar(J(Y,ia[aff],ib[aff],h),True);aa=loc[ia[aff]];bb=loc[ib[aff]];cg=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
 M=coo_matrix((np.r_[cg[la],-cg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,3*len(active))).tocsr();b=(vals-lim).ravel();assert b.min(initial=0)>-1e-8;b=np.maximum(b,0);b-=np.minimum(.00005,b*.4)
 sel=b<np.asarray(abs(M).sum(1)).ravel()*trust+1e-9;return M[sel],b[sel]
def contour_rows(Y,trust):
 P=WG@Y;d=GT-P;L=np.linalg.norm(d,axis=1);sel=L>.1
 return sparse_vector(WG[sel],-d[sel]/L[sel,None]),-np.minimum(L[sel],trust*.35)
def solve_planes(Y,planes,MB,bB,allow,MR,bR,trust):
 src=np.array([p[0]for p in planes]).reshape(-1,3);W0=matrix(src);P0=W0@Y;ng=len(planes);basic=np.array([p[1]for p in planes]);alt=np.array([p[3]for p in planes]);u0=np.array([p[2]for p in planes]);u1=np.array([p[4]for p in planes]);sel=np.ones(ng,bool)
 MC,bC=contour_rows(Y,trust);active0=np.unique(np.r_[W0.indices,MB.indices//3,MR.indices//3,MC.indices//3]);support=set(active0.tolist())
 for i in active0:
  for ax in range(3):
   for sign in [-1,1]:
    c=coord[i].copy();c[ax]+=sign
    if (c>=0).all()and(c<n).all():support.add(np.ravel_multi_index(c,tuple(n)))
 active=np.setdiff1d(np.array(sorted(support)),fixed)
 loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);cols=(active[:,None]*3+np.arange(3)).ravel();MM,bM=material_matrix(Y,active,trust)
 # Constraint on neighboring displacement difference for smoothness.
 rr=[];cc=[];vv=[];sb=[]
 for j in active:
  for ax in range(3):
   for sign in [-1,1]:
    c=coord[j].copy();c[ax]+=sign
    if (c<0).any()or(c>=n).any():continue
    k=np.ravel_multi_index(c,tuple(n))
    if loc[k]>=0 and k<j:continue
    for d in range(3):
     for sign0 in [-1,1]:
      rr.append(len(sb));cc.append(3*loc[j]+d);vv.append(sign0)
      if loc[k]>=0:rr.append(len(sb));cc.append(3*loc[k]+d);vv.append(-sign0)
      sb.append(trust*.5)
 SM0=coo_matrix((vv,(rr,cc)),shape=(len(sb),nv)).tocsr()
 na=int(allow.sum());nr=len(bR);nc=len(bC);ns=ng+na+nr+nc;Z=lambda m,n:csr_matrix((m,n));I=eye(nv,format='csr');S1=coo_matrix((-np.ones(3*ng),(np.arange(3*ng),np.repeat(np.arange(ng),3))),shape=(3*ng,ns)).tocsr();S2=coo_matrix((-np.ones(na),(np.flatnonzero(allow),ng+np.arange(na))),shape=(len(bB),ns)).tocsr();S3=coo_matrix((-np.ones(nr),(np.arange(nr),ng+na+np.arange(nr))),shape=(nr,ns)).tocsr()
 S4=coo_matrix((-np.ones(nc),(np.arange(nc),ng+na+nr+np.arange(nc))),shape=(nc,ns)).tocsr()
 def run(chosen):
  A=np.where(chosen[:,None],alt,basic);u=np.where(chosen,u1,u0);MP=sparse_vector(W0,np.repeat(A,3,axis=0))[:,cols];bP=np.repeat(u,3)-(np.repeat(A,3,axis=0)*P0).sum(1)
  M=vstack([hstack([MM,Z(MM.shape[0],nv+ns)]),hstack([SM0,Z(SM0.shape[0],nv+ns)]),hstack([MP,Z(3*ng,nv),S1]),hstack([MB[:,cols],Z(len(bB),nv),S2]),hstack([MR[:,cols],Z(nr,nv),S3]),hstack([MC[:,cols],Z(nc,nv),S4]),hstack([I,-I,Z(nv,ns)]),hstack([-I,-I,Z(nv,ns)])],format='csr')
  r=linprog(np.r_[np.zeros(nv),np.full(nv,.001),np.ones(ng),np.full(na,.3),np.full(nr,.03),np.full(nc,.004)],A_ub=M,b_ub=np.r_[bM,sb,bP,bB,bR,bC,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv+[(0,None)]*ns,method='highs-ipm',options={'time_limit':45})
  return r
 r=run(sel)
 if not r.success:return None,dict(success=False,message=r.message)
 r0=r;sl0=r.x[2*nv:2*nv+ng];sel[sl0>1e-6]=False
 r1=run(sel)
 if r1.success and r1.fun<r.fun:r=r1
 out=np.zeros_like(Y);out[active]=r.x[:nv].reshape(-1,3);q=r.x[2*nv:];return out,dict(success=True,active=len(active),muscleGuides=ng,boneGuides=len(bB),boneInitiallyAdverse=na,rim=nr,muscleSlackBefore=float(sl0.sum()),muscleSlackAfter=float(q[:ng].sum()),boneSlack=float(q[ng:ng+na].sum()),rimSlack=float(q[ng+na:ng+na+nr].sum()),contourSlack=float(q[ng+na+nr:].sum()),contourGuideCount=nc,objective=float(r.fun))
empty=coo_matrix((0,N)).tocsr();E=np.empty((0,3));e=np.empty(0)
Y,Q0,ok=solve(ref.copy(),0.,empty,E,e,empty,E,e,75);assert ok
# Evaluate initial independent material-valid chart and progressively try
# hard guarded steps. Do not save geometry if final full gates fail.
hist=[];start2=time.time();prior=None
for stage,trust in enumerate([1.5,2.]):
 br,MB,bB,allowed=all_bone_planes(Y,trust);mr,planes=muscleGuide(Y);MR,bR=rim_rows(Y);baseCount=sum(q['exactNewParentCount']for q in mr);boneCount=sum(q['adverse']for q in br);row=dict(stage=stage,trust=trust,beforeMuscle=baseCount,beforeBone=boneCount,initialMaterial=measures(Y),forwardReciprocal=br,muscleRows=mr)
 print('base',stage,baseCount,boneCount,'guards',len(planes),len(bB),flush=True)
 delta,meta=solve_planes(Y,planes,MB,bB,allowed,MR,bR,trust);row['lp']=meta;print('LP',meta,flush=True)
 if delta is None:hist.append(row);break
 winner=None
 for alpha in [1.,.5,.25,.125]:
  Q=Y+alpha*delta;q=measures(Q)
  if not good(q):continue
  b2,_,_,_=all_bone_planes(Q,trust);m2,_=muscleGuide(Q);bc=sum(x['adverse']for x in b2);mc=sum(x['exactNewParentCount']for x in m2);unc=sum(x['uncertain']for x in b2+m2);rank=bc/ max(boneCount,1)+mc/max(baseCount,1)
  print('trial',alpha,mc,bc,unc,rank,flush=True)
  if unc==0 and rank<2 and bc<=boneCount and mc<=baseCount and q['actualSourceContourTargetRMSMm']<=row['initialMaterial']['actualSourceContourTargetRMSMm']+.05 and (winner is None or rank<winner[0]):winner=(rank,Q,dict(alpha=alpha,muscle=mc,bone=bc,uncertain=unc,material=q))
  if time.time()-start2>540:break
 row['acceptedWithinDiagnostic']=winner[2]if winner else None;hist.append(row)
 (G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,stageHistory=hist,screenedBones=[b[0]for b in B],excludedBones=excludedBones,owners=len(fixed),releaseReady=False),indent=2)+'\n')
 if winner is None:break
 Y=winner[1]
 # Temporary audit payload only, never commit or adopt absent exact gates.
 np.savez_compressed(Path('../grid1400')/(tag+'.npz'),lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=np.empty(0,int),locallyReleasedPosteriorNodes=np.empty(0,int))
 if time.time()-start2>540:break
# Temporary field is permitted only to conduct independent exact audits; remove on rejection.
for *_,M in B:M.close()
print('diagnostic finished',flush=True)
