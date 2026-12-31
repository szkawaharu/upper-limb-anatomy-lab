from pathlib import Path
p=Path('research/20261231-1630/combined-lastdense1630.py').read_text();old="exec(compile(s,'combined-lastdense','exec'))";exec(compile(p.rsplit(old,1)[0],'lastdense-prepare','exec'))
s=s.replace("name=tag+'-combined-lastdense1630'","name=tag+'-combined-adaptive1630'").replace("seed=seed0+'-patchguard1630-crease1630-dense-scap1630'","seed=seed0+'-patchguard1630-crease1630-dense-scap1630-adaptive1630'")
exec(compile(s,'combined-adaptive','exec'))
