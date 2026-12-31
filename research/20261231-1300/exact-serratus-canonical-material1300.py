"""Exact material certificate with canonical atlas rational affine source
occupancy. Reuse unchanged dyadic determinant/singular/area criteria."""
from pathlib import Path
s=Path('research/20261231-1000/exact-grid-occupied1000.py').read_text().replace("D=Path('/tmp/native-lat-field0200');M=json.load(open(D/'manifest.json'))","D=Path('../grid1300/serratus');M=json.load(open(D/'canonical-manifest.json'))").replace("Path(__file__).with_name('material-occupancy1000.py')","Path('research/20261231-1300/canonical-serratus-occupancy1300.py')")
exec(compile(s,'exact-canonical-serratus-material','exec'))
