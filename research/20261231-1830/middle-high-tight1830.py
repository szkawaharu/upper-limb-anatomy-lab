"""Independent full decoded-source conservative numerical signed-depth
bounds for all82 bones, measured high135. 0.1 threshold unchanged."""
from pathlib import Path
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text()
s=s.replace("exec(compile(s,'tight-bone-prep','exec'))","s=s.replace(\"exec(compile(s0,'adaptive-bone-prep','exec'))\",\"s0=s0.replace(\\\"if x['angle']==105\\\",\\\"if x['angle']==135\\\")\\nexec(compile(s0,'adaptive-bone-prep','exec'))\")\nexec(compile(s,'tight-bone-prep','exec'))")
s=s.replace("G=Path('../grid1700')","G=Path('../grid1830/middle-tight')").replace("angle=105","angle=135")
exec(compile(s,'middle-high-tight','exec'))
