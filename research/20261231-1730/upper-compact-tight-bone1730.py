from pathlib import Path
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text().replace("middle-source-mm.bin","trap-source-mm.bin").replace("middle-decoded.bin","trap-decoded.bin").replace("middle-faces.bin","trap-faces.bin").replace("middle-parents.bin","trap-parents.bin").replace("G=Path('../grid1700')","G=Path('../grid1730')").replace("tight-bone-'+mode+'-1700.json","upper-tight-bone-'+mode+'-1730.json")
exec(compile(s,'upper-tight-bone','exec'))
