"""Exact original conforming source partition replay at 134.5° measured rig."""
from pathlib import Path
s=Path('research/20261231-2100/evaluate-shared-midpost2100.py').read_text()
assert s.count("R=Path('/tmp/stock-component1000')")==1 and s.count('angle=135;')==1
s=s.replace("R=Path('/tmp/stock-component1000')","R=Path('/tmp/stock-neighbor0000')").replace('angle=135;','angle=134.5;')
exec(compile(s,'exact-measured-neighbor','exec'))
