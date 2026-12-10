"""Prepare exact native candidate surface samples, without editing the site."""
import hashlib,json
from pathlib import Path
import numpy as np
from material_pose import material_to_world
r=Path('test-results')
read=lambda p:json.loads(p.read_text())
poses=read(r/'volume/high-angle-rig.json')
rows=read(r/'volume/high-angle-volume-predictor.json')
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    center=cage['centerWorld']; scale=float(cage['worldUnitsPerMm'])
    faces=cage['sourceFaces']
assert scale==.00555 and len(faces)==46402
angles={16:'corrected-0.25',30:'corrected-1.0',90:'corrected-1.0'}
for angle,mode in angles.items():
    row,=[x for x in rows if x['angle']==angle and x['mode']==mode]
    pose,=[p for p in poses if p['angle']==angle]
    p=r/'volume'/row['file']
    assert p.parent==r/'volume' and hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
    with np.load(p,allow_pickle=False) as data:
        assert np.array_equal(faces,data['faces'])
        pts=material_to_world(data['surface'],pose,center,scale)
    assert pts.shape==(23187,3) and np.isfinite(pts).all()
    out={'angle':angle,'mode':mode,'sha256':row['sha256'],'pts':pts.tolist(),'faces':faces.ravel().tolist(),
         'rig':{k:pose[k] for k in ('a','b','scapula','scale')}}
    (r/f'candidate-{angle}.json').write_text(json.dumps(out,separators=(',',':')))
