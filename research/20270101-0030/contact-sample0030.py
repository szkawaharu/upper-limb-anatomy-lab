"""Exact source-parent contact at measured rig sample; source stock same."""
from pathlib import Path
s=Path('research/20261231-2030/contact-shared-midpost2030.py').read_text();assert s.count("R=Path('/tmp/stock-component1000')")==1;s=s.replace("R=Path('/tmp/stock-component1000')","R=Path('/tmp/stock-grid0030')")
exec(compile(s,'measured-grid-contact','exec'))
