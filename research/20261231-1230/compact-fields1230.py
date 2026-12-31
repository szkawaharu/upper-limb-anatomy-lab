"""Same exact compact recovery as common1200, distinct archives by candidate
family so no duplicated atlas or baseline field."""
from pathlib import Path
import sys,re
family=sys.argv.pop(2);assert re.fullmatch(r'[a-z0-9-]+',family)
base=Path('research/20261231-1200/compact-common1200.py').read_text().replace("research/20261231-1200","research/20261231-1230").replace("common-recovery1200",f"fields-{family}-1230")
exec(compile(base,'exact-common-1230-recovery','exec'))
