"""Exact Bernstein test of numerically unresolved material chord tets."""
from pathlib import Path
s=Path('research/20270101-0000/exact-pending-chord0000.py').read_text();assert s.count("G=Path('../grid0000')")==1;s=s.replace("G=Path('../grid0000')","G=Path('../grid0030')");exec(compile(s,'segment-exact-pending','exec'))
