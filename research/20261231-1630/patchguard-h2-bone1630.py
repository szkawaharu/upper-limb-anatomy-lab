from pathlib import Path
s=Path('research/20261231-1600/local-h2-bone1600.py').read_text().replace('middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600.npz','middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630.npz').replace('local-h2-bone1600.json','patchguard-h2-bone1630.json')
exec(compile(s,'patchguard-h2-bone','exec'))
