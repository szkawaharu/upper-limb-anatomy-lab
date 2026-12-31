"""Separate source-oriented neighbor control plus coherent contour and
bone objectives. Original attachment and exact gates unchanged. Source
order is a local soft proposal, not whole-body acceptance."""
from pathlib import Path
src=Path('research/20261231-1230/refine-coarse-coverage1230.py').read_text()
# Insert transformations before final compile, not inside a quoted wrapper.
i=src.index("assert 'm.coarseBasis'")
inject="""base=base.replace("tag=f'commoncoarsecover-", "tag=f'commonorder-")
base=base.replace("cw=float(os.environ.get(\\\"COVERAGE_WEIGHT\\\",\\\"10\\\"))", "cw=float(os.environ.get(\\\"COVERAGE_WEIGHT\\\",\\\"10\\\"));og=load('og',Path('research/20261231-1230/source-neighbor-order1230.py'));order=og.SourceOrder(g,ch,mode);ow=float(os.environ.get('ORDER_WEIGHT','4'))")
base=base.replace("c0=coverage.metric(Y)", "c0=coverage.metric(Y);o0=order.metric(Y)")
base=base.replace("+cw*c0['coverageLoss'],**b0,**n0,**c0", "+cw*c0['coverageLoss']+ow*o0['sourceNeighborLoss'],**b0,**n0,**c0,**o0")
base=base.replace("G=ch.gradproject(G+neighborWeight*gn+cw*gc)", "_,go=order.metric(Y,True);G=ch.gradproject(G+neighborWeight*gn+cw*gc+ow*go)")
base=base.replace("'coverageWeight':cw", "'coverageWeight':cw,'sourceOrderWeight':ow")
base=base.replace("'cover',round(q['coverageProjectionRMSmm']", "'order',q['sourceNeighborViolation'],'cover',round(q['coverageProjectionRMSmm']")
assert 'ow*go' in base and 'order=og.SourceOrder' in base
"""
src=src[:i]+inject+src[i:]
exec(compile(src,'source-order-outer','exec'))
