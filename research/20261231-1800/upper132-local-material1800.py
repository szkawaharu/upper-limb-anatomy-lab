from pathlib import Path
s=Path('research/20261231-1600/hybrid-exact-material1600.py').read_text().replace("Path('../grid1500')","Path('../grid1800')")
exec(compile(s,'upper132-local-material','exec'))
