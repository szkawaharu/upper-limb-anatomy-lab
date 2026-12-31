"""Separate same-weight soft scapular guide comparison; no ownership
changes. Does not automatically replace stock lift or shared field."""
from pathlib import Path
s=Path('research/20261231-1700/major-separate1700.py').read_text()
s=s.replace("tag='major-separate-a105-h4-1700'","tag='major-weight-separate-a105-h4-1700'")
s=s.replace("guide=X+q[par]-c[par]","""from scipy.spatial.transform import Rotation
rig=pose['meta']['bones']['scapula'];rot=Rotation.from_quat(rig['q']);tx=lambda a:rot.apply(a-np.asarray(rig['rest'])/S)+np.asarray(rig['p'])/S
stockGuide=X+q[par]-c[par];guide=X+(tx(X)-X)*w[par,None];q=c+(tx(c)-c)*w[:,None];print('same-weight vs stock raw RMS',np.sqrt(np.mean(np.sum((guide-stockGuide)**2,axis=1))),flush=True)""")
s=s.replace("sourceWeightsSHA=f['weights']['sha'],originalTrueOwners=0","sourceWeightsSHA=f['weights']['sha'],target='same original stock weights applied to measured scapula transform; separate research guide',originalTrueOwners=0")
exec(compile(s,'major-weight-separate','exec'))
