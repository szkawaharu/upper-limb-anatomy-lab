"""Independent contour-guided optimization of a fresh certified mathematical
common initializer. Use free source vertices around actual WebKit openings;
do not force impossible stock same-source projected positions. Source
attachments, global monotonicity, material bounds and slide guard unchanged.
Coverage is a soft proposal; body and real device checks remain mandatory."""
from pathlib import Path
base=Path('research/20261231-1230/refine-neighbor1230.py').read_text()
# Pass through original wrapper and inject separate visual objective.
base=base.replace("assert 'neighborWeight*gn'", """base=base.replace("tag=f'commonneighbor-", "tag=f'commoncoverage-")
base=base.replace("neighbor=ng.Neighbor(g,ch,mode)", "neighbor=ng.Neighbor(g,ch,mode);cg=load('cg',Path('research/20261231-1230/coverage-guide1230.py'));coverage=cg.Coverage(g,ch,mode);cw=float(os.environ.get('COVERAGE_WEIGHT','8'))")
base=base.replace("n0=neighbor.score(Y)", "n0=neighbor.score(Y);c0=coverage.metric(Y)")
base=base.replace("weight*b0['actualWitnessDepthSeverity']+.2*s+neighborWeight*n0['neighborProxyLoss'],**b0,**n0", "weight*b0['actualWitnessDepthSeverity']+.02*s+neighborWeight*n0['neighborProxyLoss']+cw*c0['coverageLoss'],**b0,**n0,**c0")
base=base.replace("v.objective(Y,.2)", "v.objective(Y,.02)")
base=base.replace("G=ch.gradproject(G+neighborWeight*gn)", "_,gc=coverage.metric(Y,True);G=ch.gradproject(G+neighborWeight*gn+cw*gc)")
base=base.replace("'neighborWeight':neighborWeight","'neighborWeight':neighborWeight,'coverageWeight':cw")
base=base.replace("'mono',round(q['monoMin']", "'cover',round(q['coverageProjectionRMSmm'],3),round(q['coverageBehindStockRMSmm'],3),'mono',round(q['monoMin']")
assert 'neighborWeight*gn'""")
exec(compile(base,'free-coverage-wrapper','exec'))
