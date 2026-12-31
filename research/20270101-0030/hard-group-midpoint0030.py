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
rep("GX=np.array([r['source']for r in grows]);","forceTargets={(q['A'],q['B'],q['parentA'],q['parentB'])for q in guideMeta['targets']};forcedGroups=set();forcedChildren=0;forceMargin=float(os.environ.get('QA_FORCE_MARGIN','.001'));GX=np.array([r['source']for r in grows]);")
rep('def cut(nodes,ww,ax,bound):','def cut(nodes,ww,ax,bound,force=False):')
rep(' if not m.any():return',' if not m.any():\n  assert not force or bound>=-1e-10, ("target fixed",bound)\n  return')
rep(' if not good.any():return',' if not good.any():\n  assert not force or bound>=-1e-10, ("target no gradient",bound)\n  return')
rep('rhs.append(float(max(0,bound)))','rhs.append(float(bound if force else max(0,bound)))')
rep("   if (int(pa[i]),c) in old:skipped+=1;continue\n   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)\n   if gap<=1e-9:\n    # Could be source-existing contact; do not use numerically ambiguous\n    # axis as evidence of separation. Retain for exact independent check.\n    ambiguous+=1;continue", """   key=(k,l,int(pa[i]),c);targeted=key in forceTargets
   if (int(pa[i]),c) in old and not targeted:skipped+=1;continue
   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)
   if gap<=1e-9:
    if targeted:
     bound=float((B0@ax).min()-forceMargin)
     for v in ids:cut(j[v],w[v],ax,bound-float(m0[v]@ax),True)
     forcedGroups.add(key);forcedChildren+=1
    else:ambiguous+=1
    continue""")
rep('M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();','assert forcedGroups==forceTargets,(forcedGroups,forceTargets);print("HARD GROUPS",len(forcedGroups),"child cuts",forcedChildren,flush=True);M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();')
rep("constraints=A0.shape[0],contact=stats","constraints=A0.shape[0],hardGroups=len(forcedGroups),hardChildren=forcedChildren,hardMarginMm=forceMargin,contact=stats")
rep(" for t in [.75,1,.5,.25]:"," for t in [1.]:")
exec(compile(s,'hard-group-midpoint','exec'))
