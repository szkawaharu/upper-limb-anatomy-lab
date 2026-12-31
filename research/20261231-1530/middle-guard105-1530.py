"""Same-source middle 105 free-node bone-aware refinement, fixed source
owners and soft ray target kept. Reject any loss of original shape."""
from pathlib import Path
import itertools
p=Path('research/20261231-1430/middle-boneguard1430.py').read_text()
p=p.replace("if x['angle']==60)","if x['angle']==105)").replace("middle-separate-a60-h16-1430.json","middle-separate-a105-h16-1530.json").replace("boneguard1430","boneguard1530").replace("time.time()-ts>450","time.time()-ts>240")
p=p.replace("t=load('tr','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;D=t.D;H=t.H;S=t.S","D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;t=SimpleNamespace();nd=load('nd','research/20261231-1330/native-depth1330.py')\ngs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def weights('):gs.index('def locks(')]);exec(gs[gs.index('def tetra_edges('):gs.index('def metrics(')]);g=SimpleNamespace(weights=weights,tetra_edges=tetra_edges,J=J)\ngs=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(gs[gs.index('def met('):gs.index('def proj(')]);ar=SimpleNamespace(met=met)")
p=p.replace("rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))","rr=json.load(open('/tmp/stock-component1000/receipt.json'))")
p=p.replace("exec(compile(s,'middle-boneguard','exec'))","s=s.replace(\"rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))\",\"rr=json.load(open('/tmp/stock-component1000/receipt.json'))\")\nexec(compile(s,'middle-boneguard','exec'))")
exec(compile(p,'middle-guard105','exec'))
