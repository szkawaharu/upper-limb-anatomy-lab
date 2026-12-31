from pathlib import Path
import sys
angle=125
s=Path('research/20261231-1400/trap-exact-contact1400.py').read_text().replace("if x['angle']==135","if x['angle']==angle").replace('/tmp/stock-component1000','/tmp/stock-component125-1800')
exec(compile(s,'contact-upper125','exec'))
