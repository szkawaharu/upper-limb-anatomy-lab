from pathlib import Path
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text().replace("middle-source-mm.bin","major-source-mm.bin").replace("middle-decoded.bin","major-decoded.bin").replace("middle-faces.bin","major-faces.bin").replace("middle-parents.bin","major-parents.bin").replace("tight-bone-'+mode+'-1700.json","major-tight-bone-'+mode+'-1700.json")
exec(compile(s,'major-tight-bone','exec'))
