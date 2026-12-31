from pathlib import Path
s=Path('research/20261231-1630/patchguard-h2-evaluate1630.py').read_text().replace("name=tag+'-patchguard1630'","name=tag+'-crease1630'").replace("seed=seed0+'-patchguard1630'","seed=seed0+'-patchguard1630-crease1630'")
exec(compile(s,'crease-h2-evaluate','exec'))
