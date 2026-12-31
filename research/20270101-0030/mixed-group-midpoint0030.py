"""Diagnostic mixed-integer selected-parent feasibility using alternative
SAT separating axes. True source ownership, conservative material and
near-pair/bone constraints are hard. For every child of a selected
parent group choose one axis; independent exact audit still mandatory."""
from pathlib import Path
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
rep("if x['angle']==135","if x['angle']==134.75")
rep("G=Path('../grid2330')","G=Path('../grid0030')")
rep("GX=np.array([r['source']for r in grows]);","forceTargets={(q['A'],q['B'],q['parentA'],q['parentB'])for q in guideMeta['targets']};forcedGroups=set();forcedChildren=0;forceRows={};childOptions={};axisParent={};childGroup={};forceMargin=float(os.environ.get('QA_FORCE_MARGIN','.001'));GX=np.array([r['source']for r in grows]);")
rep('def cut(nodes,ww,ax,bound):','def cut(nodes,ww,ax,bound,force=None):')
rep(' if not m.any():return',' if not m.any():\n  assert not force or bound>=-1e-10, ("target fixed",bound)\n  return')
rep(' if not good.any():return',' if not good.any():\n  assert not force or bound>=-1e-10, ("target no gradient",bound)\n  return')
rep('rhs.append(float(max(0,bound)))','rhs.append(float(bound if force else max(0,bound)))\n if force:forceRows[i]=force')
# Generate diverse legal directions, not a claimed exact MTV.
rep("for k in ['v60DeltMid','v60DeltPost']:\n X=np.fromfile", """def alternate_axes(T,U):
 ea=T[[1,2,0]]-T;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-12]/ln[ln>1e-12,None];ax=np.r_[ax,-ax];g=(U@ax.T).min(0)-(T@ax.T).max(0)
 out=[]
 for j in np.argsort(-g):
  v=ax[j];gap=float(g[j])
  if gap+trust*np.abs(v).sum()<forceMargin-1e-10:continue
  if any(float(v@w[1])>.995 for w in out):continue
  out.append((gap,v))
  if len(out)>=int(os.environ.get('QA_AXIS_CAP','5')):break
 return out
for k in ['v60DeltMid','v60DeltPost']:
 X=np.fromfile""")
rep("   if (int(pa[i]),c) in old:skipped+=1;continue\n   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)\n   if gap<=1e-9:\n    # Could be source-existing contact; do not use numerically ambiguous\n    # axis as evidence of separation. Retain for exact independent check.\n    ambiguous+=1;continue", """   key=(k,l,int(pa[i]),c);targeted=key in forceTargets
   if (int(pa[i]),c) in old and not targeted:skipped+=1;continue
   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)
   if gap<=1e-9:
    if targeted:
     ck=(k,l,i,c);opts=[];childGroup[ck]=key
     for j0,(g0,ac) in enumerate(alternate_axes(m0[ids],B0)):
      bound=float((B0@ac).min()-forceMargin);bv=[bound-float(m0[v]@ac)for v in ids]
      if any(a0< -1e-10 and not np.any((loc[j[v]]>=0)&(w[v]>1e-12)) for v,a0 in zip(ids,bv)):continue
      ak=ck+(j0,);opts.append(ak);axisParent[ak]=(ck,key,g0)
      for v,a0 in zip(ids,bv):cut(j[v],w[v],ac,a0,ak)
     childOptions[ck]=opts;forcedGroups.add(key);forcedChildren+=1
    else:ambiguous+=1
    continue""")
rep('M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();','assert forcedGroups==forceTargets,(forcedGroups,forceTargets);print("DISJUNCTIVE GROUPS",len(forcedGroups),"children",forcedChildren,"axes",len(axisParent),flush=True);M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();')
rep("I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')\nans=linprog(np.r_[-v,np.full(nv,.001)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':120})", """from scipy.optimize import milp,Bounds,LinearConstraint
groups=sorted(forceTargets);gidx={g:i for i,g in enumerate(groups)};axes=sorted(axisParent);axidx={k:i for i,k in enumerate(axes)};na=len(axes);ng=len(groups);nb0=na+ng
# Conditional halfspaces: y=1 activates all child/axis rows.
r2=[];c2=[];v2=[];ub=b0.copy()
for i,k in forceRows.items():
 row=M1[i];M=max(float(trust*np.abs(row.data).sum()-rhs[i])+1e-6,1e-6);ri=M0.shape[0]+i;r2.append(ri);c2.append(axidx[k]);v2.append(M);ub[ri]+=M
Cbin=coo_matrix((v2,(r2,c2)),shape=(A0.shape[0],nb0)).tocsr()
I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));Z=csr_matrix((nv,nb0));mat=vstack([hstack([A0,O,Cbin]),hstack([I,-I,Z]),hstack([-I,-I,Z])],format='csr')
eqr=[];eqc=[];eqv=[]
for ri,(ck,opts) in enumerate(childOptions.items()):
 for ak in opts:eqr.append(ri);eqc.append(axidx[ak]);eqv.append(1.)
 eqr.append(ri);eqc.append(na+gidx[childGroup[ck]]);eqv.append(-1.)
E=coo_matrix((eqv,(eqr,eqc)),shape=(len(childOptions),nb0)).tocsr();mat=vstack([mat,hstack([csr_matrix((len(childOptions),2*nv)),E])],format='csr')
upper=np.r_[ub,np.zeros(2*nv),np.zeros(len(childOptions))];lower=np.r_[np.full(len(ub)+2*nv,-np.inf),np.zeros(len(childOptions))]
integ=np.r_[np.zeros(2*nv,dtype=int),np.ones(nb0,dtype=int)];cost=np.r_[np.zeros(nv),np.full(nv,.0001),np.zeros(na),-np.ones(ng)]
br=Bounds(np.r_[np.full(nv,-trust),np.zeros(nv+nb0)],np.r_[np.full(2*nv,trust),np.ones(nb0)])
phase=milp(cost,integrality=integ,bounds=br,constraints=LinearConstraint(mat,lower,upper),options={'time_limit':float(os.environ.get('QA_MILP_LIMIT','100')),'mip_rel_gap':.03})
phaseInfo=dict(status=int(phase.status),solver=str(phase.message),objective=float(phase.fun)if phase.fun is not None else None,mipGap=float(getattr(phase,'mip_gap',0)or 0))
chosen=set();selectedAxes=set()
if phase.x is not None:
 x=phase.x[2*nv:];assert np.max(abs(x-np.rint(x)),initial=0)<1e-5
 chosen={g for g,z0 in zip(groups,x[na:])if z0>.5};selectedAxes={k for k,z0 in zip(axes,x[:na])if z0>.5};assert all(sum(k in selectedAxes for k in vals)==int(childGroup[ck]in chosen)for ck,vals in childOptions.items())
phaseInfo.update(selected=len(chosen),axesSelected=len(selectedAxes));print('DISJUNCTIVE SOLVE',phaseInfo,'chosen',sorted(chosen),flush=True)
if not chosen:
 from types import SimpleNamespace
 ans=SimpleNamespace(success=False,message='No selected full parent group')
else:
 keep=np.array([i not in forceRows or forceRows[i] in selectedAxes for i in range(M1.shape[0])]);M1=M1[keep];rhs=np.asarray(rhs)[keep].tolist();A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs]
 I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 ans=linprog(np.r_[-v*.001,np.ones(nv)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':60})
""")
rep("constraints=A0.shape[0],contact=stats","constraints=A0.shape[0],hardGroups=len(forcedGroups),hardChildren=forcedChildren,axisOptions=len(axisParent),phaseOne=phaseInfo,chosenHardGroups=sorted(chosen),chosenAxes=sorted(selectedAxes),contact=stats")
rep(" for t in [.75,1,.5,.25]:"," for t in [1.]:")
rep("if key[0] or q['guideProgress']<=0 or q['maxLinearGuardViolation']>1e-7:continue","if key[0] or q['maxLinearGuardViolation']>1e-7:continue")
exec(compile(s,'mixed-group-midpoint','exec'))
