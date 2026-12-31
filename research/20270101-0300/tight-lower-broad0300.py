"""Conservative all-82 lower-trapezius depth audit at measured rig;
unchanged numerical threshold; output isolated by tag and angle."""
from pathlib import Path
import sys
tag=sys.argv[1];angle=float(sys.argv.pop(2));assert angle in [30,60,90,135,171,134.5,134.75]
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
s0=s[:s.index("seed='middle-a105")]+s[s.index("sr=json.load(open(R/'receipt.json'))"):s.index("out=[];summary=")]
assert "if x['angle']==105" in s0;s0=s0.replace("if x['angle']==105",f"if x['angle']=={angle}").replace('/tmp/stock-component1000','/tmp/stock-broad0300')
exec(compile(s0,'middle-bone-prep0100','exec'))
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text();s=s[s.index("G=Path('../grid1700')"):];s=s.replace("G=Path('../grid1700')",f"G=Path('../grid0300/tight-{tag}-{angle:g}')").replace('angle=105',f'angle={angle}').replace('middle-source-mm.bin','lower-source-mm.bin').replace('middle-decoded.bin','lower-decoded.bin').replace('middle-faces.bin','lower-faces.bin').replace('middle-parents.bin','lower-parents.bin')
exec(compile(s,'middle-tight0100','exec'))
