"""Original canonical middle source partition at verified 105 pose."""
from pathlib import Path
s=Path('research/20261231-1430/evaluate-middle1430.py').read_text().replace("if x['angle']==60)","if x['angle']==105)")
exec(compile(s,'evaluate-middle105','exec'))
