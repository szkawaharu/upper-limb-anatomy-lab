"""Source exact canonical rhomboid-major partition, unchanged source atlas
parent/edge topology. Standard exact H4 zero-phase Freudenthal cells."""
from pathlib import Path
s=Path('research/20261231-1430/partition-middle-canonical1430.py').read_text().replace('middle-canonical','major-canonical').replace('v59TrapMiddle','v58RhomboidMajor')
exec(compile(s,'major-partition','exec'))
