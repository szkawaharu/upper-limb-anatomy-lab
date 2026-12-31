from pathlib import Path
s=Path('research/20261231-1600/compact-mixed-h4-1600.py').read_text().replace("R=Path('research/20261231-1600')","R=Path('research/20261231-1630')")
exec(compile(s,'compact-patchguard','exec'))
