"""Same-source 82-bone point delta, independently from solver planes.
A point diagnostic is necessary, not a full triangle clearance test."""
from pathlib import Path
import sys,json,hashlib,numpy as np
D=Path('../grid1000');O=D/'coupled1030';P=Path('research/20261231-1000');labels=sys.argv[1:]
assert labels
src=(P/'contact-bone-delta1000.py').read_text()
# Replace reference V and candidate W sections with hash-checked fixed arrays.
start=src.index("D=Path('../grid1000');chosen=");end=src.index("sr=json.load",start)
src=src[:start]+'''D=Path('../grid1000');V={}
for name in candidateLabels:
 mode=json.load(open(D/'coupled1030'/(name+'.json')))['mode']
 manifest='selected90-component-material1000.json' if mode=='fixed' else 'guarded-selected90-material1000.json'
 baseline=next(r for r in json.load(open('research/20261231-1000/'+manifest))['rows'] if r['mode']==mode)
 p=D/('combined90-fixed.f32' if mode=='fixed' else 'guarded-combined90-slide.f32')
 b=p.read_bytes();assert H(b)==baseline['combinedPositionSHA'];V[name]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S
'''+src[end:]
start=src.index('W={}');end=src.index('rows=[]',start)
src=src[:start]+'''W={}
for name in candidateLabels:
 r=json.load(open(D/'coupled1030'/(name+'.json')));b=(D/'coupled1030'/(name+'.f32')).read_bytes();assert H(b)==r['combinedSHA'];W[name]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S
'''+src[end:]
src=src.replace("Path('research/20261231-1000/contact-bone-delta1000.json')","D/'coupled1030'/('bone-delta-'+'-'.join(candidateLabels)+'.json')")
# Parenthesize constructed output Path.
src=src.replace("D/'coupled1030'/('bone-delta-'+'-'.join(candidateLabels)+'.json').write_text","(D/'coupled1030'/('bone-delta-'+'-'.join(candidateLabels)+'.json')).write_text")
exec(compile(src,'independent-bone-delta1000','exec'),{'candidateLabels':labels})
