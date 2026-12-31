from pathlib import Path
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text().replace("middle-last-local-h2-1600-patchguard1630-part","middle-last-local-h2-1600-densenull1630-part").replace("'patchguard-H2'","'densenull-H2'").replace("dense-local-h2-bone1630.json","densenull-bone1630.json").replace("'dense-h2-'+bone","'densenull-h2-'+bone")
exec(compile(s,'densenull-dense-bone','exec'))
