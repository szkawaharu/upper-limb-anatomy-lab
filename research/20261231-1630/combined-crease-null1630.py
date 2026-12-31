"""Exact combination of independently corrected global H4 outside the
protected cube and exact rational owner-null H2 inside the cube. All
216 coarse patch nodes byte-identical, 602 fine boundary nodes exactly
equal. Independent mixed/dense/render audit required."""
from pathlib import Path
s=Path('research/20261231-1630/densenull-h2-evaluate1630.py').read_text()
# Use the existing wrapper output transformations directly (last exec).
old="exec(compile(s,'densenull-h2-evaluate','exec'))"
exec(compile(s.rsplit(old,1)[0],'dense-prepare','exec'))
s=s.replace("name=tag+'-densenull1630'","name=tag+'-combined1630'").replace("name+'-hybrid1600-","(tag+'-densenull1630')+'-hybrid1600-")
s=s.replace("seed=lr['seed'];global4=", "seed0=lr['seed'];seed=seed0+'-patchguard1630-crease1630';global4=")
s=s.replace("assert H(global4['field'].tobytes())==lrec['globalFieldSHA'];", """old4=np.load(D/(seed0+'.npz'));assert H(old4['field'].tobytes())==lrec['globalFieldSHA'];node=np.indices(tuple(global4['n'])).reshape(3,-1).T*4+global4['lo'];inside4=((node>=local['lo'])&(node<=local['lo']+(local['n']-1)*2)).all(1);assert inside4.sum()==216 and np.array_equal(global4['field'][inside4],old4['field'][inside4]);gsha=H(global4['field'].tobytes());""")
s=s.replace("x['fieldSHA']==lrec['globalFieldSHA']","x['fieldSHA']==gsha").replace("'globalMaterialSHA':lrec['globalFieldSHA']","'globalMaterialSHA':gsha")
exec(compile(s,'combined-crease-null','exec'))
