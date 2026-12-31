from pathlib import Path
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text().replace("G=Path('../grid1700')","G=Path('../grid1730')").replace("tight-bone-'+mode+'-1700.json","tight-bone-'+mode+'-1730.json")
exec(compile(s,'tight-bone-multiview','exec'))
