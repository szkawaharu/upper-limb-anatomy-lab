"""Alternative source-sided rib motion objective and full mixed-contact
proposals, with identical true pin/material/ambient and slide guards.
This remains a separate research-only candidate; source tangent planes
are not clinical surfaces or acceptance."""
from pathlib import Path
import sys
base=Path('research/20261231-1230/refine-neighbor1230.py').read_text()
# Inject modifications into wrapper before compile. Keep exact previous
# constraints; candidate has a distinct label, no prior failed body accepted.
base=base.replace("assert 'neighborWeight*gn'", """base=base.replace("tag=f'commonneighbor-", "tag=f'commonside-")
base=base.replace("neighbor=ng.Neighbor(g,ch,mode)", "neighbor=ng.Neighbor(g,ch,mode);sm=load('sm',Path('research/20261231-1230/source-side-bone1230.py'));side=sm.SourceSide(m,bones);sideWeight=float(os.environ.get('SIDE_WEIGHT','4'))")
base=base.replace("n0=neighbor.score(Y)", "n0=neighbor.score(Y);s0=side.metric(Y)")
base=base.replace("+neighborWeight*n0['neighborProxyLoss'],**b0,**n0", "+neighborWeight*n0['neighborProxyLoss']+sideWeight*s0['sourceSideSeverity'],**b0,**n0,**s0")
base=base.replace("G=ch.gradproject(G+neighborWeight*gn)", "_,gs=side.metric(Y,True);G=ch.gradproject(G+neighborWeight*gn+sideWeight*gs)")
base=base.replace("'neighborWeight':neighborWeight","'neighborWeight':neighborWeight,'sourceSideWeight':sideWeight")
base=base.replace("'mono',round(q['monoMin']", "'sourceSide',q['sourceSideDeficits'],'mono',round(q['monoMin']")
assert 'neighborWeight*gn'""")
exec(compile(base,'source-side-wrapper','exec'))
