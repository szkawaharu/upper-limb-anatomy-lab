"""Exact parent/tetra conforming partition of separate raw serratus source.
Source-world Float64 is retained and no undeclared attachment assigned.
Existing rational source partition algorithm reused with verified source
manifest and independent directory."""
from pathlib import Path
s=Path('research/20261231-1200/partition-common-parallel1200.py').read_text()
s=s.replace("P=Path('/tmp/native-lat-field0200')","P=Path('../grid1300/serratus')").replace("../grid1200/partition-h","../grid1300/serratus-partition-h")
s=s.replace("src=Path('research/20261231-1000/partition16-1000.py').read_text()","src=Path('research/20261231-1000/partition16-1000.py').read_text().replace(\"P=Path('/tmp/native-lat-field0200')\",\"P=Path('../grid1300/serratus')\")")
s=s.replace("stem='common-source-partition1200'","stem='serratus-source-partition1300'")
exec(compile(s,'parallel-serratus-source-partition','exec'))
