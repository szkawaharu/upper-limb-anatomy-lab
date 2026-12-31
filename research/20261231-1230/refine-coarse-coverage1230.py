"""Smooth coarse-control tangent update of a fresh common cert initializer.
The evaluated fine H12 field, original pin/guard/material/monotone gates
and exact split source remain unchanged. Coarse interpolation limits update
roughness only; no downsampling of geometry or acceptance relaxation."""
from pathlib import Path
base=Path('research/20261231-1200/refine-common1200.py').read_text()
base=base.replace("tag=f'commonrefine-","tag=f'commoncoarsecover-")
base=base.replace("weight=float(w);t0=", "weight=float(w);neighborWeight=float(__import__('os').environ.get('NEIGHBOR_WEIGHT','6'));t0=")
base=base.replace("for f in O.glob('common-fixed*-bone-ledger.json.gz'):", "for f in [*O.glob('common-fixed*-bone-ledger.json.gz'),*O.glob('common-refine12-bone-ledger.json.gz')]:")
base=base.replace('bones=bm.DynamicBones(m)','bones=bm.DynamicBones(m)\nng=load("ng",Path("research/20261231-1230/neighbor-objective1230.py"));neighbor=ng.Neighbor(g,ch,mode);cg=load("cg",Path("research/20261231-1230/coverage-guide1230.py"));coverage=cg.Coverage(g,ch,mode);cw=float(os.environ.get("COVERAGE_WEIGHT","10"))')
base=base.replace("b0=bones.refresh({0:Y},False)","b0=bones.refresh({0:Y},False);n0=neighbor.score(Y);c0=coverage.metric(Y)")
base=base.replace("'objective':weight*b0['actualWitnessDepthSeverity']+.2*s,**b0","'objective':weight*b0['actualWitnessDepthSeverity']+.02*s+neighborWeight*n0['neighborProxyLoss']+cw*c0['coverageLoss'],**b0,**n0,**c0")
base=base.replace('v.objective(Y,.2)','v.objective(Y,.02)')
base=base.replace('G=ch.gradproject(G)','_,gn=neighbor.score(Y,True);_,gc=coverage.metric(Y,True);G=ch.gradproject(G+neighborWeight*gn+cw*gc)')
base=base.replace("'bone',q['actualWitnessDepthDeficits'],'mono'","'bone',q['actualWitnessDepthDeficits'],'neighbor',q['neighborProxyOverlaps'],'cover',round(q['coverageProjectionRMSmm'],3),round(q['coverageBehindStockRMSmm'],3),'mono'")
base=base.replace("time.time()-t0>360","time.time()-t0>450")
base=base.replace("'scope':__doc__","'scope':'Coarse smooth tangent-control optimization of exact fine common chart; original attachment/material/monotone/slide gates, no clinical/release claims','neighborWeight':neighborWeight,'coverageWeight':cw")
base=base.replace("trust=.25", "trust=1.5").replace("min(.35,trust", "min(1.5,trust")
base=base.replace("m.extraInequalities=extra", "m.extraInequalities=extra;from scipy.sparse import coo_matrix,kron,eye;nc=np.ceil((n-1)/2).astype(int)+1;nodes=(np.indices(tuple(n)).reshape(3,-1).T*h+lo);jj,ww=g.weights(nodes,lo,nc,2*h);B0=coo_matrix((ww.ravel(),(np.repeat(np.arange(N),4),jj.ravel())),shape=(N,int(np.prod(nc)))).tocsr();m.coarseBasis=kron(B0,eye(3),format='csr')")
base=base.replace("exec(compile(s,'monotone-local-lp','exec'),tm.__dict__)", "s=s.replace(' c=m.flatten(G);',' B=m.coarseBasis;A=A@B;E=E@B; c=B.T@m.flatten(G);').replace(\"'variables':N\",\"'variables':B.shape[1],'fineVariables':N\").replace('return d,meta','return np.asarray(B@d),meta');exec(compile(s,'monotone-coarse-local-lp','exec'),tm.__dict__)")
assert 'm.coarseBasis' in base and 'cw*gc' in base
exec(compile(base,'coarse-common-refine','exec'))
