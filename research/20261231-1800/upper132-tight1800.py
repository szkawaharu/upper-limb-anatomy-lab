"""Numerical conservative full decoded-source upper trapezius surface
depth bound at actual 132 degrees, all82 bones. Same 0.1 mm threshold
and numerical method; not exact interval or clinical proof."""
from pathlib import Path
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text()
# Override only actual rig angle selection in the existing source prelude.
s=s.replace("exec(compile(s,'tight-bone-prep','exec'))","s=s.replace(\"exec(compile(s0,'adaptive-bone-prep','exec'))\",\"s0=s0.replace(\\\"if x['angle']==105\\\",\\\"if x['angle']==132\\\")\\nexec(compile(s0,'adaptive-bone-prep','exec'))\")\nexec(compile(s,'tight-bone-prep','exec'))")
s=s.replace("middle-source-mm.bin","trap-source-mm.bin").replace("middle-decoded.bin","trap-decoded.bin").replace("middle-faces.bin","trap-faces.bin").replace("middle-parents.bin","trap-parents.bin").replace("G=Path('../grid1700')","G=Path('../grid1800/upper132-tight')").replace("angle=105","angle=132").replace("tight-bone-'+mode+'-1700.json","upper132-tight-'+mode+'-1800.json")
exec(compile(s,'upper132-tight','exec'))
