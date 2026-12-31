"""Conservative exact canonical raw atlas source occupancy, same material
criteria and exact grid thresholds. No tiny-cell omission or topology edit."""
from pathlib import Path
s=Path('research/20261231-1000/material-occupancy1000.py').read_text().replace('for k,v in enumerate(x):\n   t=(Q.from_float(float(v))/scale-loq[k])/hq','a,b,c=[Q(float(v))for v in x];mm=(-(a+14),Q(17,10)/scale+c-1341,b+72+Q(2,25)/scale)\n  for k,v in enumerate(mm):\n   t=(v-loq[k])/hq')
assert 'mm=(-(a+14)' in s
exec(compile(s,'canonical-atlas-occupancy','exec'))
