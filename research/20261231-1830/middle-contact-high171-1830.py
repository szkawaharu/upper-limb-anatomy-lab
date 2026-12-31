"""171 exact mixed parent contact on identical middle/scapula field,
with independently measured 171 other-muscle stock rig. No release."""
from pathlib import Path
import sys,os
D=Path('../grid1400');seed=sys.argv[1];tag=seed+'-171';P=D/(seed+'-part');O=D/(tag+'-part');O.mkdir(exist_ok=True)
for f in P.iterdir():
 q=O/f.name
 if f.is_file() and not q.exists():os.link(f,q)
sys.argv[1]=tag
s=Path('research/20261231-1430/middle-contact1430.py').read_text().replace("D/'trap-sampled-60-part'","D/'upper135-local-h6-transfer1800-part'").replace("'angle':60","'angle':171")
exec(compile(s,'middle-contact-high171','exec'))
