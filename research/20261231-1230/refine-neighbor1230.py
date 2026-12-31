"""Paired independent local refinement of a common mathematical initializer
using original bone depth reserve, guard, and identified stock neighbor
source-separated triangle witnesses. No source points or release changed."""
from pathlib import Path
import sys
base=Path('research/20261231-1200/refine-common1200.py').read_text()
base=base.replace("tag=f'commonrefine-","tag=f'commonneighbor-")
base=base.replace("weight=float(w);t0=", "weight=float(w);neighborWeight=float(__import__('os').environ.get('NEIGHBOR_WEIGHT','6'));t0=")
base=base.replace("for f in O.glob('common-fixed*-bone-ledger.json.gz'):", "for f in [*O.glob('common-fixed*-bone-ledger.json.gz'),*O.glob('common-refine12-bone-ledger.json.gz')]:")
base=base.replace('bones=bm.DynamicBones(m)','bones=bm.DynamicBones(m)\nng=load("ng",Path("research/20261231-1230/neighbor-objective1230.py"));neighbor=ng.Neighbor(g,ch,mode)')
base=base.replace("b0=bones.refresh({0:Y},False)","b0=bones.refresh({0:Y},False);n0=neighbor.score(Y)")
base=base.replace("'objective':weight*b0['actualWitnessDepthSeverity']+.2*s,**b0","'objective':weight*b0['actualWitnessDepthSeverity']+.2*s+neighborWeight*n0['neighborProxyLoss'],**b0,**n0")
base=base.replace('G=ch.gradproject(G)','_,gn=neighbor.score(Y,True);G=ch.gradproject(G+neighborWeight*gn)')
base=base.replace("'bone',q['actualWitnessDepthDeficits'],'mono'","'bone',q['actualWitnessDepthDeficits'],'neighbor',q['neighborProxyOverlaps'],round(q['neighborProxyLoss'],4),'mono'")
base=base.replace("time.time()-t0>360","time.time()-t0>480")
base=base.replace("'scope':__doc__","'scope':'Paired diagnostic neighbor-aware local common-map refinement; fixed triangle SAT proxy, original true pins and material gates unchanged; exact full contacts independent','neighborWeight':neighborWeight")
assert 'neighborWeight*gn' in base and 'neighbor.score(Y)' in base
exec(compile(base,'common-neighbor-refinement','exec'))
