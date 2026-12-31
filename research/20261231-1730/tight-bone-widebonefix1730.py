from pathlib import Path
s=Path('research/20261231-1730/tight-bone-multiview1730.py').read_text().replace("Path('../grid1730')","Path('../grid1730/widebonefix-tight')")
exec(compile(s,'tight-bone-widebonefix','exec'))
