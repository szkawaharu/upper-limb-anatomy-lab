from pathlib import Path
import sys
angle=float(sys.argv.pop(1));s=Path('research/20261231-1400/trap-exact-contact1400.py').read_text().replace("if x['angle']==135","if x['angle']==angle").replace('/tmp/stock-component1000','/tmp/stock-phase1830')
exec(compile(s,'upper-phase-contact','exec'))
