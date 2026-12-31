from pathlib import Path
p=Path('research/20261231-1630/combined-adaptive1630.py').read_text()
old="exec(compile(s,'combined-adaptive','exec'))";exec(compile(p.rsplit(old,1)[0],'adaptive-combine-prep','exec'))
s=s.replace("name=tag+'-combined-adaptive1630'","name=tag+'-combined-widebonefix1730'").replace("seed=seed0+'-patchguard1630-crease1630-dense-scap1630-adaptive1630'","seed=seed0+'-patchguard1630-crease1630-dense-scap1630-adaptive1630-multiviewwide1730-widebonefix1730'")
exec(compile(s,'combined-widebonefix','exec'))
