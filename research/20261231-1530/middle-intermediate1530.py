"""Separate middle-trapezius research candidate at original intermediate
poses. Uses identical source owner masks and full ambient material
bound. Soft source-ray targets remain optional, not new attachments."""
from pathlib import Path
import itertools
from types import SimpleNamespace
s=Path('research/20261231-1430/middle-separate-chart1430.py').read_text()
start=s.index("t=load('t'");end=s.index("s=json.load(open(R/'receipt.json'))",start)
s=s[:start]+"""D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');k='v59TrapMiddle';a=int(sys.argv[1]);h=float(sys.argv[2]);ts=time.time();tag=f'middle-separate-a{a}-h{h:g}-1530'
gs=Path('research/20261231-1000/component-grid1000.py').read_text()
exec(gs[gs.index('def weights('):gs.index('def locks(')]);exec(gs[gs.index('def tetra_edges('):gs.index('def metrics(')])
g=SimpleNamespace(weights=weights,tetra_edges=tetra_edges,J=J,graph=graph)
gs=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(gs[gs.index('def met('):gs.index('def proj(')])
ar=SimpleNamespace(met=met)
"""+s[end:]
s=s.replace("D/'lower-all-source1430.json'","Path('../grid1500/intermediate-all-source1530.json')")
exec(compile(s,'middle-intermediate','exec'))
