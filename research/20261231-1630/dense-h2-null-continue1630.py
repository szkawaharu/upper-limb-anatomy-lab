"""Continue only the independently exact-owner/whole-82 dense checked
H2 nullspace candidate (112 full dense points, 58 clavicle). Preserve
same exact owner nullspace and material/contact criteria. No adoption
before independent exact re-projection and audits."""
from pathlib import Path
import numpy as np
G=Path('../grid1500');base=np.load(G/'middle-last-local-h2-1600.npz');projected=np.load(G/'middle-last-local-h2-1600-densenull1630-hybrid1600-meta.npz')
warm=G/'middle-last-local-h2-1600-densenull-warm1630.npz'
np.savez_compressed(warm,lo=base['lo'],n=base['n'],step=base['step'],field=projected['field'],referenceRotation=base['referenceRotation'],fixed=base['fixed'],free=base['free'],base=base['base'])
s=Path('research/20261231-1630/dense-h2-null-correct1630.py').read_text();old="exec(compile(s,'dense-null-correct','exec'))";exec(compile(s.rsplit(old,1)[0],'null-prepare','exec'))
s=s.replace("tag='middle-last-local-h2-1600-densenull1630'","tag='middle-last-local-h2-1600-densenull2-1630'").replace("L=np.load('../grid1500/middle-last-local-h2-1600.npz')","L=np.load('../grid1500/middle-last-local-h2-1600-densenull-warm1630.npz')").replace("range(18)","range(24)")
exec(compile(s,'dense-null-continue','exec'))
