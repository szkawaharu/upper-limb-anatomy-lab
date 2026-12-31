"""Exact same source-parent contact ledger using 134.5 actual-rig stock replay."""
from pathlib import Path
s=Path('research/20261231-2030/contact-shared-midpost2030.py').read_text()
assert s.count("R=Path('/tmp/stock-component1000')")==1
s=s.replace("R=Path('/tmp/stock-component1000')","R=Path('/tmp/stock-neighbor0000')")
exec(compile(s,'exact-neighbor-contact','exec'))
