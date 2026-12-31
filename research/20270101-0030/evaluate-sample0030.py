"""Exact owner and conforming source replay at one measured rig sample."""
import sys
from pathlib import Path
angle=float(sys.argv.pop(2));assert 134.5<=angle<=135
s=Path('research/20261231-2100/evaluate-shared-midpost2100.py').read_text();assert s.count('angle=135;')==1 and s.count("R=Path('/tmp/stock-component1000')")==1
s=s.replace('angle=135;',f'angle={angle};').replace("R=Path('/tmp/stock-component1000')","R=Path('/tmp/stock-grid0030')")
exec(compile(s,'exact-measured-grid-pose','exec'))
