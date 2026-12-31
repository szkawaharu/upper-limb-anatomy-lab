from pathlib import Path
p=Path('research/20261231-1630/combined-crease-null2-1630.py').read_text()
old="exec(compile(s,'combined-crease-null2','exec'))"
exec(compile(p.rsplit(old,1)[0],'combined2-prepare','exec'))
s=s.replace("name=tag+'-combined2-1630'","name=tag+'-combined-dense-scap1630'").replace("seed=seed0+'-patchguard1630-crease1630'","seed=seed0+'-patchguard1630-crease1630-dense-scap1630'")
exec(compile(s,'combined-dense-scap','exec'))
