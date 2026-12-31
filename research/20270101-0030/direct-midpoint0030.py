"""Unchanged conservative source/material and near-contact optimizer at134.75."""
from pathlib import Path
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();assert s.count("if x['angle']==135")==1 and s.count("G=Path('../grid2330')")==1
s=s.replace("if x['angle']==135","if x['angle']==134.75").replace("G=Path('../grid2330')","G=Path('../grid0030')")
exec(compile(s,'midpoint-constrained','exec'))
