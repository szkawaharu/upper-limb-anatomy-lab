"""Independent all stock muscle mixed LAT contacts excluding the replaced
serratus (measured in joint native exact audit separately). Preserve
original source parent identity, exact true pins. No release claim."""
from pathlib import Path
import sys
mode=sys.argv[1];sys.argv=[sys.argv[0],mode]
s=Path('research/20261231-1230/neighbor-ledger1230.py').read_text().replace("O=Path('../grid1230')","O=Path('../grid1300')").replace("names=[x['id'] for x in sr['source'] if x['id']!='v59Lat'];assert len(names)==16","names=[x['id'] for x in sr['source'] if x['id'] not in ['v59Lat','v58Serratus']];assert len(names)==15").replace("f'{prefix}-{m}-h12-p000-w{weight}'","f'joint-native-serratus-{m}-h12-lat'").replace("f'neighbor-summary-{prefix}-w{weight}-1230.json'","f'joint-lat-stock-summary-{modes[0]}-1300.json'")
exec(compile(s,'joint-lat-stock-exact','exec'))
