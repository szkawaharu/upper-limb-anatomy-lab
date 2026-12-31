"""Original exact canonical middle source partition at measured 135;
135 and171 share scapula and middle-stock geometry. No release."""
from pathlib import Path
s=Path('research/20261231-1430/evaluate-middle1430.py').read_text().replace("if x['angle']==60)","if x['angle']==135)")
exec(compile(s,'evaluate-middle-high','exec'))
