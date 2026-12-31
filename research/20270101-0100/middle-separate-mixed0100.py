"""Alternative separating-axis selection with partial group feasibility.
Fixed true owners, all neighbor/bone/depth safety constraints unchanged;
exact independent audit required. No material gate relaxation."""
from pathlib import Path
s=Path('research/20270101-0100/middle-separate-opt0100.py').read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
rep("forceRows={};margin=","forceRows={};childOptions={};childGroup={};axisParent={};margin=")
rep("affectedBounds=(Y0[pts].min(0)-trust*1.01,Y0[pts].max(0)+trust*1.01)", """def alternate_axes(T,U):
 ea=T[[1,2,0]]-T;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-12]/ln[ln>1e-12,None];ax=np.r_[ax,-ax];g=(U@ax.T).min(0)-(T@ax.T).max(0);out=[]
 for j in np.argsort(-g):
  v=ax[j];gap=float(g[j])
  if gap+trust*np.abs(v).sum()<margin-1e-10:continue
  if any(float(v@w[1])>.995 for w in out):continue
  out.append((gap,v))
  if len(out)>=int(os.environ.get('QA_AXIS_CAP','6')):break
 return out
affectedBounds=(Y0[pts].min(0)-trust*1.01,Y0[pts].max(0)+trust*1.01)""")
rep("""    bound=float((U@ax).min()-margin)
    for v in ids:
     oldlen=len(rhs);cut(j[v],w[v],ax,bound-float(Y0[v]@ax),True)
     if len(rhs)>oldlen:forceRows[oldlen]=tgt
    forced.add(tgt);forcedChild+=1""","""    ck=(key,i,cc);opts=[];childGroup[ck]=tgt
    for j0,(g0,ax0) in enumerate(alternate_axes(Y0[ids],U)):
     bound=float((U@ax0).min()-margin);bv=[bound-float(Y0[v]@ax0)for v in ids]
     if any(a0< -1e-10 and not np.any((loc[j[v]]>=0)&(w[v]>1e-12))for v,a0 in zip(ids,bv)):continue
     ak=ck+(j0,);opts.append(ak);axisParent[ak]=(ck,tgt,g0)
     for v,a0 in zip(ids,bv):
      oldlen=len(rhs);cut(j[v],w[v],ax0,a0,True)
      if len(rhs)>oldlen:forceRows[oldlen]=ak
    childOptions[ck]=opts;forced.add(tgt);forcedChild+=1""")
rep("ans=linprog(np.r_[-v,np.full(nv,.003)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90})","""from scipy.optimize import milp,Bounds,LinearConstraint
groups=sorted(forceTargets);gidx={g:i for i,g in enumerate(groups)};axes=sorted(axisParent);axidx={k:i for i,k in enumerate(axes)};na=len(axes);ng=len(groups);nb0=na+ng
r2=[];c2=[];v2=[];ub=b0.copy()
for i,k in forceRows.items():
 row=M1[i];M=max(float(trust*np.abs(row.data).sum()-rhs[i])+1e-6,1e-6);ri=M0.shape[0]+i;r2.append(ri);c2.append(axidx[k]);v2.append(M);ub[ri]+=M
Cbin=coo_matrix((v2,(r2,c2)),shape=(A0.shape[0],nb0)).tocsr();Z=csr_matrix((nv,nb0));mat=vstack([hstack([A0,O,Cbin]),hstack([I,-I,Z]),hstack([-I,-I,Z])],format='csr')
eqr=[];eqc=[];eqv=[]
for ri,(ck,opts)in enumerate(childOptions.items()):
 for ak in opts:eqr.append(ri);eqc.append(axidx[ak]);eqv.append(1.)
 eqr.append(ri);eqc.append(na+gidx[childGroup[ck]]);eqv.append(-1.)
E=coo_matrix((eqv,(eqr,eqc)),shape=(len(childOptions),nb0)).tocsr();mat=vstack([mat,hstack([csr_matrix((len(childOptions),2*nv)),E])],format='csr')
upper=np.r_[ub,np.zeros(2*nv),np.zeros(len(childOptions))];lower=np.r_[np.full(len(ub)+2*nv,-np.inf),np.zeros(len(childOptions))]
integ=np.r_[np.zeros(2*nv,dtype=int),np.ones(nb0,dtype=int)];cost=np.r_[np.zeros(nv),np.full(nv,.0001),np.zeros(na),-np.ones(ng)]
br=Bounds(np.r_[np.full(nv,-trust),np.zeros(nv+nb0)],np.r_[np.full(2*nv,trust),np.ones(nb0)])
phase=milp(cost,integrality=integ,bounds=br,constraints=LinearConstraint(mat,lower,upper),options={'time_limit':float(os.environ.get('QA_MILP_LIMIT','70')),'mip_rel_gap':.05})
phaseInfo=dict(status=int(phase.status),solver=str(phase.message),objective=float(phase.fun)if phase.fun is not None else None,mipGap=float(getattr(phase,'mip_gap',0)or 0));chosen=set();selectedAxes=set()
if phase.x is not None:
 x=phase.x[2*nv:];assert np.max(abs(x-np.rint(x)),initial=0)<1e-5
 chosen={g for g,t0 in zip(groups,x[na:])if t0>.5};selectedAxes={k for k,t0 in zip(axes,x[:na])if t0>.5};assert all(sum(k in selectedAxes for k in vals)==int(childGroup[ck]in chosen)for ck,vals in childOptions.items())
phaseInfo.update(selected=len(chosen),axes=len(axes),axisSelected=len(selectedAxes));print('MIXED',phaseInfo,'chosen',sorted(chosen),flush=True)
if not chosen:
 from types import SimpleNamespace
 ans=SimpleNamespace(success=False,message='No selected full parent group')
else:
 keep=np.array([i not in forceRows or forceRows[i] in selectedAxes for i in range(M1.shape[0])]);M1=M1[keep];rhs=np.asarray(rhs)[keep].tolist();A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs];O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 ans=linprog(np.r_[-v*.001,np.ones(nv)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':60})
""")
rep("forcedGroups=sorted(forced),forcedChildren=forcedChild,solver","forcedGroups=sorted(forced),chosenGroups=sorted(chosen),chosenAxes=sorted(selectedAxes),phaseOne=phaseInfo,forcedChildren=forcedChild,solver")
rep("if forced:s=s.replace(","if chosen:s=s.replace(")
rep("exec(compile(s,'middle-material-polish','exec'))","if chosen:s=s.replace(\"if key[0] or q['guideProgress']<=0 or q['maxLinearGuardViolation']>1e-7:continue\",\"if key[0] or q['maxLinearGuardViolation']>1e-7:continue\")\nexec(compile(s,'middle-material-polish','exec'))")
exec(compile(s,'middle-mixed-wrapper','exec'))
