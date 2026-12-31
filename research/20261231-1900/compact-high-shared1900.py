from pathlib import Path
import sys
kind=sys.argv.pop(1)
if kind=='middle':
 s=Path('research/20261231-1430/middle-shared1430.py').read_text().replace("(P/(stem+'-exact.json.gz'))","(Path('../grid1500')/(tag+'-source')/'new-exact.json.gz')").replace("middle-shared1430.json","middle-shared1900.json")
else:
 assert kind=='trap';sys.argv += ['001','24'];s=Path('research/20261231-1730/upper-compact-shared1730.py').read_text().replace("grid1500","grid1800").replace('shared1730.json','shared1900.json')
exec(compile(s,'compact-high-shared','exec'))
