from pathlib import Path
s=Path('research/20261231-1430/middle-shared1430.py').read_text().replace("middle-canonical-partition-h16-p000","middle-canonical-partition-h4-p000").replace("middle-shared1430.json","full-h4-shared1600.json")
exec(compile(s,'full-h4-shared','exec'))
