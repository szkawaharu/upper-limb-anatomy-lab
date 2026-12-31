"""Separate output directory for each exact posterior candidate so concurrent
research audits cannot overwrite a receipt from another field."""
from pathlib import Path
import sys
a=int(sys.argv.pop(1));tag=sys.argv[1];s=Path('research/20261231-1830/middle-high-tight1830.py').read_text().replace("if x['angle']==135","if x['angle']=="+str(a)).replace("angle=135","angle="+str(a)).replace('../grid1830/middle-tight','../grid1930/tight-'+str(a)+'-'+tag)
needle="exec(compile(s,'middle-high-tight','exec'))"
s=s.replace(needle,"s=s.replace('middle-source-mm.bin','deltpost-source-mm.bin').replace('middle-decoded.bin','deltpost-decoded.bin').replace('middle-faces.bin','deltpost-faces.bin').replace('middle-parents.bin','deltpost-parents.bin')\n"+needle)
exec(compile(s,'posterior-tight-1930','exec'))
