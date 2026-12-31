"""Independent source-indexed 38-point closest patch signed depth."""
from pathlib import Path
import sys
label=sys.argv[1];O=Path('../grid1100')
s=Path('research/20261231-1030/audit-sliding1030.py').read_text().replace("D/'coupled1030'/(label+'.json')","Path('../grid1100')/(label+'-combined.json')").replace("D/'coupled1030'/(label+'.f32')","Path('../grid1100')/(label+'.f32')").replace("D/'coupled1030'/(label+'-sliding-distance.json')","Path('../grid1100')/(label+'-sliding-distance.json')")
exec(compile(s,'independent-sliding','exec'))
