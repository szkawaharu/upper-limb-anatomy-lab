"""Match all original source points against all 82 actual bone surfaces,
compare individual source-indexed depth witnesses to unchanged 16mm
fixed/guarded baseline. A point diagnostic is not triangle clearance."""
from pathlib import Path
import sys,json,hashlib,numpy as np
D=Path('../grid1000');O=Path('../grid1100');P=Path('research/20261231-1000');H=lambda b:hashlib.sha256(b).hexdigest()
labels=sys.argv[1:];assert labels
for name in labels:
 a=np.load(O/(name+'.npz'));mode=json.load(open(O/(name+'.json')))['mode'];baseline=D/('combined90-fixed.f32'if mode=='fixed'else 'guarded-combined90-slide.f32');b=np.fromfile(baseline,'<f4').reshape(-1,3).copy();b[a['sourceIndices']]=a['position'];b.tofile(O/(name+'.f32'));q={'mode':mode,'combinedSHA':H((O/(name+'.f32')).read_bytes()),'sourceLocalFieldSHA':H(a['field'].tobytes())};(O/(name+'-combined.json')).write_text(json.dumps(q))
src=(Path('research/20261231-1030/audit-bone-delta1030.py')).read_text()
# reuse matched source and actual bone code with only new candidate locations
src=src.replace("labels=sys.argv[1:]","labels=sys.argv[1:]")
src=src.replace("D/'coupled1030'/(name+'.json')","Path('../grid1100')/(name+'-combined.json')")
src=src.replace("D/'coupled1030'/(name+'.f32')","Path('../grid1100')/(name+'.f32')")
src=src.replace("D/'coupled1030'/('bone-delta-'+","Path('../grid1100')/('bone-delta-'+")
exec(compile(src,'all82-point-audit','exec'))
