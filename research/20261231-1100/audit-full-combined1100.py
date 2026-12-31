"""Independent all82 point bone audit for exact combined source arrays
already saved by local/joint numerical research."""
from pathlib import Path
import sys,json,hashlib
O=Path('../grid1100');labels=sys.argv[1:];assert labels
H=lambda b:hashlib.sha256(b).hexdigest()
for label in labels:
 p=O/(label+'.json');q=json.load(open(p));b=(O/(label+'.f32')).read_bytes();assert H(b)==q['combinedSHA'];(O/(label+'-combined.json')).write_text(json.dumps({'mode':q['mode'],'combinedSHA':q['combinedSHA']}))
src=Path('research/20261231-1030/audit-bone-delta1030.py').read_text().replace("D/'coupled1030'/(name+'.json')","Path('../grid1100')/(name+'-combined.json')").replace("D/'coupled1030'/(name+'.f32')","Path('../grid1100')/(name+'.f32')").replace("D/'coupled1030'/('bone-delta-'+","Path('../grid1100')/('bone-delta-'+")
exec(compile(src,'independent-all82-combined','exec'))
