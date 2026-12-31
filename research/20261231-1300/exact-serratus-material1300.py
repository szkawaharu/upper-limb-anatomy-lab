"""Independent exact dyadic material certificate using serratus's own
closed raw source occupancy rather than LAT's source manifest."""
from pathlib import Path
s=Path('research/20261231-1000/exact-grid-occupied1000.py').read_text().replace("D=Path('/tmp/native-lat-field0200')","D=Path('../grid1300/serratus')").replace("Path(__file__).with_name('material-occupancy1000.py')","Path('research/20261231-1000/material-occupancy1000.py')")
exec(compile(s,'exact-serratus-material','exec'))
