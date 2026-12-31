"""Independent same-source whole-body bone-point audit at measured 171
with new upper-trap chart, compare seed not only historical."""
from pathlib import Path
s=Path('research/20261231-1400/trap-bone-final1400.py').read_text()
i=s.index("exec(compile(s,'trap-bone-final-audit','exec'))")
s=s[:i]+"""s=s.replace("if x['angle']==135)","if x['angle']==171)").replace("'angle':135","'angle':171").replace("trap-bone-final1400.json","rayfit-bone171-1430.json")
exec(compile(s,'ray-fit-bone171','exec'))
"""
exec(compile(s,'rayfit-bone171','exec'))
