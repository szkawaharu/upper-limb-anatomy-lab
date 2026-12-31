from pathlib import Path
import sys
a=float(sys.argv.pop(1));tag=str(a).replace('.','p');parent='upper-phase-parent-'+tag+'-1830';z=Path('research/20261231-1800/evaluate-upper132-local1800.py').read_text().replace('trap-intermediate-132-1500',parent)
exec(compile(z,'phase-h6-eval','exec'))
