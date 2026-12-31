"""Exact source-conforming field replay at an actually measured stock rig."""
import sys
from pathlib import Path
angle=float(sys.argv.pop(2));assert angle in [134.5,134.75,135]
s=Path('research/20261231-2100/evaluate-shared-midpost2100.py').read_text();assert s.count('angle=135;')==1;s=s.replace('angle=135;',f'angle={angle};')
exec(compile(s,'measured-source-replay','exec'))
