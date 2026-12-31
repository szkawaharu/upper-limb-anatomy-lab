from pathlib import Path
s=Path('research/20261231-1800/dense-upper132-bone1800.py').read_text().replace("seed='trap-intermediate-132-1500';tag=seed+'-boneguard'","seed='upper132-local-h6-1800';tag=seed+'-bonecontact1800'").replace('dense-upper132-','dense-upper132-hybrid-')
exec(compile(s,'dense-upper132-hybrid','exec'))
