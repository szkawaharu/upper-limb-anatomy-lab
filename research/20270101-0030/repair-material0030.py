"""Reuse minimal L1 material repair with true/frozen original support held."""
from pathlib import Path
s=Path('research/20270101-0000/neighbor-material-repair0000.py').read_text();assert s.count("G=Path('../grid0000')")==1;s=s.replace("G=Path('../grid0000')","G=Path('../grid0030')");exec(compile(s,'midpoint-material-repair','exec'))
