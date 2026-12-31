"""Original canonical H4 source partition at verified 105 pose with
fixed point equalities preserved by exact nullspace correction."""
from pathlib import Path
s=Path('research/20261231-1430/evaluate-middle1430.py').read_text().replace("if x['angle']==60)","if x['angle']==105)").replace('middle-canonical-partition-h16-p000','middle-canonical-partition-h4-p000')
exec(compile(s,'evaluate-middle105-h4','exec'))
