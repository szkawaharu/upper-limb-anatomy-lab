"""Independent exact source-parent separated contact at original
intermediate poses using verified CPU-replayed stock neighbors, not
a physical device or clinical claim."""
from pathlib import Path
import sys
angle=float(sys.argv.pop(1));assert angle in [45,75,105,130,132]
s=Path('research/20261231-1400/trap-exact-contact1400.py').read_text().replace("if x['angle']==135)","if x['angle']==angle)")
exec(compile(s,'intermediate-trap-contact','exec'))
