"""Re-evaluate the same exact H2 patch partition under a new global H4
candidate whose 216 local coarse nodes are byte-identical to prior.
Recheck exact boundary, true owner high, and all local shape."""
from pathlib import Path
s=Path('research/20261231-1630/local-h2-evaluate1630.py').read_text()
s=s.replace("name=tag+'-surface1630'","name=tag+'-patchguard1630'")
s=s.replace("seed=lr['seed'];global4=", "seed0=lr['seed'];seed=seed0+'-patchguard1630';global4=")
s=s.replace("assert H(global4['field'].tobytes())==lrec['globalFieldSHA'];", """old4=np.load(D/(seed0+'.npz'));assert H(old4['field'].tobytes())==lrec['globalFieldSHA'];node=np.indices(tuple(global4['n'])).reshape(3,-1).T*4+global4['lo'];inside4=((node>=local['lo'])&(node<=local['lo']+(local['n']-1)*2)).all(1);assert inside4.sum()==216 and np.array_equal(global4['field'][inside4],old4['field'][inside4]);gsha=H(global4['field'].tobytes());""")
s=s.replace("x['fieldSHA']==lrec['globalFieldSHA']","x['fieldSHA']==gsha").replace("'globalMaterialSHA':lrec['globalFieldSHA']","'globalMaterialSHA':gsha")
exec(compile(s,'patchguard-h2-evaluate','exec'))
