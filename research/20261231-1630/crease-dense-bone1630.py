from pathlib import Path
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text().replace("middle-last-local-h2-1600-patchguard1630-part","middle-last-local-h2-1600-crease1630-part").replace("'patchguard-H2'","'crease-H2'").replace("dense-local-h2-bone1630.json","crease-dense-bone1630.json").replace("'dense-h2-'+bone","'crease-dense-h2-'+bone")
exec(compile(s,'crease-dense-bone','exec'))
