"""Full independent exact mixed/self audit for one paired separate-field
joint candidate, not the prior guide. Both original source parent IDs
and original raw atlas rational source preserved."""
from pathlib import Path
import sys
mode=sys.argv[1];label=f'joint-native-serratus-{mode}-h12-serratus';sys.argv=[sys.argv[0],label]
s=Path('research/20261231-1300/serratus-contact-canonical1300.py').read_text()
s=s.replace("exec(compile(s,'canonical-raw-exact-contact','exec'))","s=s.replace('commoncoarsecover-{mode}-h12-p000-w5-part','joint-native-serratus-{mode}-h12-lat-part').replace(\"jobs=[('self','serratus')]+[(typ,m)for typ in ['LAT','guide']for m in ['fixed','slide']]\",\"jobs=[('self','serratus'),('LAT',jointMode)]\").replace('len(rows)==20','len(rows)==17');jointMode=mode;exec(compile(s,'joint-canonical-exact-contact','exec'))")
exec(compile(s,'joint-serratus-contact-wrapper','exec'))
