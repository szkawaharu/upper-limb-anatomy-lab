"""Independent constrained optimizer with explicit negative-RHS halfspace
cuts for every current and near sibling child of selected original
source-separated parent groups. No soft waiver; exact contact gates after."""
from pathlib import Path
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
rep("if x['angle']==135","if x['angle']==134.75")
rep("G=Path('../grid2330')","G=Path('../grid0030')")
rep("GX=np.array([r['source']for r in grows]);","forceTargets={(q['A'],q['B'],q['parentA'],q['parentB'])for q in guideMeta['targets']};forcedGroups=set();forcedChildren=0;forceRows={};forceMargin=float(os.environ.get('QA_FORCE_MARGIN','.001'));GX=np.array([r['source']for r in grows]);")
rep('def cut(nodes,ww,ax,bound):','def cut(nodes,ww,ax,bound,force=None):')
rep(' if not m.any():return',' if not m.any():\n  assert not force or bound>=-1e-10, ("target fixed",bound)\n  return')
rep(' if not good.any():return',' if not good.any():\n  assert not force or bound>=-1e-10, ("target no gradient",bound)\n  return')
rep('rhs.append(float(max(0,bound)))','rhs.append(float(bound if force else max(0,bound)))\n if force:forceRows[i]=force')
rep("   if (int(pa[i]),c) in old:skipped+=1;continue\n   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)\n   if gap<=1e-9:\n    # Could be source-existing contact; do not use numerically ambiguous\n    # axis as evidence of separation. Retain for exact independent check.\n    ambiguous+=1;continue", """   key=(k,l,int(pa[i]),c);targeted=key in forceTargets
   if (int(pa[i]),c) in old and not targeted:skipped+=1;continue
   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)
   if gap<=1e-9:
    if targeted:
     bound=float((B0@ax).min()-forceMargin)
     for v in ids:cut(j[v],w[v],ax,bound-float(m0[v]@ax),key)
     forcedGroups.add(key);forcedChildren+=1
    else:ambiguous+=1
    continue""")
rep('M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();','assert forcedGroups==forceTargets,(forcedGroups,forceTargets);print("HARD GROUPS",len(forcedGroups),"child cuts",forcedChildren,flush=True);M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();')
rep("constraints=A0.shape[0],contact=stats","constraints=A0.shape[0],hardGroups=len(forcedGroups),hardChildren=forcedChildren,hardMarginMm=forceMargin,contact=stats")
rep("I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')\nans=linprog(np.r_[-v,np.full(nv,.001)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':120})", """groups=sorted(forceTargets);index={g:i for i,g in enumerate(groups)};ng=len(groups)
Gslack=coo_matrix((-np.ones(len(forceRows)),([M0.shape[0]+i for i in forceRows],[index[forceRows[i]]for i in forceRows])),shape=(A0.shape[0],ng)).tocsr()
I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));Z=csr_matrix((nv,ng));mat=vstack([hstack([A0,O,Gslack]),hstack([I,-I,Z]),hstack([-I,I*-1,Z])],format='csr')
weightMap={(q['A'],q['B'],q['parentA'],q['parentB']):1/(q['maxAbsGap']+.005)for q in guideMeta['selected']};wg0=np.array([weightMap[k]for k in groups]);wg0/=wg0.mean()
phase1=linprog(np.r_[-v*.001,np.full(nv,.002),wg0],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv+[(0,2.)]*ng,method='highs-ipm',options={'time_limit':90})
phaseInfo=dict(solver=str(phase1.message));chosen=set()
if phase1.success:
 slack=phase1.x[2*nv:];chosen={g for g,t in zip(groups,slack)if t<=1e-7};phaseInfo.update(slack=[dict(group=g,slackMm=float(t))for g,t in zip(groups,slack)],selected=len(chosen));print('GROUP SLACK',phaseInfo,flush=True)
if not chosen:
 from types import SimpleNamespace
 ans=SimpleNamespace(success=False,message='No zero-slack full selected group')
else:
 keep=np.array([i not in forceRows or forceRows[i] in chosen for i in range(M1.shape[0])]);M1=M1[keep];rhs=np.asarray(rhs)[keep].tolist();A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs]
 I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 ans=linprog(np.r_[-v*.001,np.full(nv,1.)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90})
""")
rep("hardGroups=len(forcedGroups),hardChildren=forcedChildren,hardMarginMm=forceMargin","hardGroups=len(forcedGroups),hardChildren=forcedChildren,hardMarginMm=forceMargin,phaseOne=phaseInfo,chosenHardGroups=sorted(chosen)")
rep(" for t in [.75,1,.5,.25]:"," for t in [1.]:")
rep("if key[0] or q['guideProgress']<=0 or q['maxLinearGuardViolation']>1e-7:continue","if key[0] or q['maxLinearGuardViolation']>1e-7:continue")
exec(compile(s,'hard-group-midpoint','exec'))
