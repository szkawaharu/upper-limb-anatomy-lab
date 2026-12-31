from pathlib import Path
s=Path('research/20261231-1430/middle-shared1430.py').read_text().replace("middle-canonical-partition-h16-p000","middle-canonical-partition-h4-p000")
exec(compile(s,'middle-shared-high4','exec'))
