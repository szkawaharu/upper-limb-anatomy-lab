"""Actual matched stock muscle interaction source-parent checks at
additional measured pose. No actual displayed or continuous claim."""
from pathlib import Path
import sys
angle=int(sys.argv.pop(1));assert angle in [30,60,90]
s=Path('research/20261231-1400/trap-exact-contact1400.py').read_text().replace("if x['angle']==135)","if x['angle']==angle)")
exec(compile(s,'sampled-trap-contact','exec'))
