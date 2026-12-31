"""Reuse original constrained optimizer at the measured neighboring pose."""
from pathlib import Path
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text()
assert s.count("R=Path('/tmp/stock-component1000')")==1 and s.count("if x['angle']==135")==1
s=s.replace("R=Path('/tmp/stock-component1000')","R=Path('/tmp/stock-neighbor0000')").replace("if x['angle']==135","if x['angle']==134.5").replace("G=Path('../grid2330')","G=Path('../grid0000')")
exec(compile(s,'measured-neighbor-bone','exec'))
