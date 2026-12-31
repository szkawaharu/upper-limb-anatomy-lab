"""Unchanged independent full82 numerical surface bounds at one measured sample."""
from pathlib import Path
import sys
k=sys.argv.pop(1);assert k in ['v60DeltMid','v60DeltPost'];tag=sys.argv[1];angle=float(sys.argv.pop(2));assert 134.5<=angle<=135
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
s0=s[:s.index("seed='middle-a105")]+s[s.index("sr=json.load(open(R/'receipt.json'))"):s.index("out=[];summary=")]
assert "if x['angle']==105" in s0 and "R=Path('/tmp/stock-component1000')" in s0;s0=s0.replace("if x['angle']==105",f"if x['angle']=={angle}").replace("R=Path('/tmp/stock-component1000')","R=Path('/tmp/stock-grid0030')")
exec(compile(s0,'measured-grid-bone-prep','exec'))
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text();s=s[s.index("G=Path('../grid1700')"):]
s=s.replace("G=Path('../grid1700')",f"G=Path('../grid2030/tight-{tag}-{k}')").replace("P=D/(name+'-part');r=json.load(open(P/'receipt.json'))",f"P=D/(name+'-parts');r=next(q for q in json.load(open(P/'receipt.json'))['rows']if q['id']=={k!r})").replace('middle-source-mm.bin',k+'-source-mm.bin').replace('middle-decoded.bin',k+'-decoded.bin').replace('middle-faces.bin',k+'-faces.bin').replace('middle-parents.bin',k+'-parents.bin').replace('angle=105',f'angle={angle}')
exec(compile(s,'tight-measured-grid','exec'))
