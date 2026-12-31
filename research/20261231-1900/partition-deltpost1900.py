"""Exact canonical posterior deltoid original raw material partition.
Only four documented cancelling sheets removed in prior source view;
all remaining 44,002 original parents, source vertices and edge
incidence retained. Same exact source, no ownership changes."""
from pathlib import Path
s=Path('research/20261231-1430/partition-middle-canonical1430.py').read_text().replace('../grid1400/neighbor-raw1430','../grid1500/deltoid-raw').replace('middle-canonical1430','deltpost-canonical1900').replace('middle-canonical-partition-h','deltpost-canonical-partition-h').replace('middle-canonical-partition1430','deltpost-canonical-partition1900').replace('v59TrapMiddle','v60DeltPost')
exec(compile(s,'posterior-deltoid-partition','exec'))
