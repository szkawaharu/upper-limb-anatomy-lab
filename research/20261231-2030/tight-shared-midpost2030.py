"""Independent conservative full decoded-source 82-bone depth bounds at 135.
Audit each muscle separately with unchanged 0.1mm gate and own raw source."""
from pathlib import Path
import sys
k=sys.argv.pop(1);assert k in ['v60DeltMid','v60DeltPost'];tag=sys.argv[1]
s=Path('research/20261231-1830/middle-high-tight1830.py').read_text()
needle="exec(compile(s,'middle-high-tight','exec'))"
s=s.replace(needle, "s=s.replace(\"P=D/(name+'-part');r=json.load(open(P/'receipt.json'))\",\"P=D/(name+'-parts');r=next(q for q in json.load(open(P/'receipt.json'))['rows']if q['id']=='"+k+"')\").replace('middle-source-mm.bin','"+k+"-source-mm.bin').replace('middle-decoded.bin','"+k+"-decoded.bin').replace('middle-faces.bin','"+k+"-faces.bin').replace('middle-parents.bin','"+k+"-parents.bin').replace('../grid1830/middle-tight','../grid2030/tight-'+tag+'-"+k+"')\n"+needle)
exec(compile(s,'shared-tight','exec'))
