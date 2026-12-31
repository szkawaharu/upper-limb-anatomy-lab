from pathlib import Path
import sys
angle=int(sys.argv.pop(1));assert angle in [135,171]
s=Path('research/20261231-1400/trap-exact-contact1400.py').read_text().replace("if x['angle']==135","if x['angle']==angle")
exec(compile(s,'contact-upperhigh','exec'))
