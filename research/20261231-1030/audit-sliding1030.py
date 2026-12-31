"""Independent closest triangle and signed penetration verification for all
38 released points, not a clinical sliding path."""
from pathlib import Path
import sys
label=sys.argv[1];src=Path('research/20261231-1000/guarded-sliding-distance1000.py').read_text()
src=src.replace("for var,fn,pre in [('guarded','guarded-selected90-material1000.json','guarded-combined90')]:\n for q in json.load(open('research/20261231-1000/'+fn))['rows']:\n  m=q['mode'];b=(D/f'{pre}-{m}.f32').read_bytes();", """for var in [label]:
 for q in [json.load(open(D/'coupled1030'/(label+'.json')))]:
  m=q['mode'];assert m=='slide';b=(D/'coupled1030'/(label+'.f32')).read_bytes();""")
src=src.replace("q['combinedPositionSHA']","q['combinedSHA']")
src=src.replace("Path('research/20261231-1000/guarded-sliding-distance1000.json')","(D/'coupled1030'/(label+'-sliding-distance.json'))")
exec(compile(src,'independent-sliding-distance1000','exec'),{'label':label})
