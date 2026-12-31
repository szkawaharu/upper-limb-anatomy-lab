"""Generate diagnostic tangent planes for previously rejected *guarded* slide
and newly tested fixed chart. These points augment existing witness sets;
fresh chart optimization never inherits rejected geometry as accepted."""
from pathlib import Path
import sys
P=Path('research/20261231-1000');D=Path('../grid1000');src=(P/'contact-planes1000.py').read_text()
start=src.index("D=Path('../grid1000');chosen=");end=src.index("sr=json.load",start)
src=src[:start]+'''D=Path('../grid1000');V={}
for label,mode in [('fixed-w0.003','fixed'),('guarded','slide')]:
 if mode=='fixed':
  a=json.load(open(D/'coupled1030'/(label+'.json')));b=(D/'coupled1030'/(label+'.f32')).read_bytes()
 else:
  a=json.load(open('research/20261231-1000/guarded-selected90-material1000.json'))['rows'][0];b=(D/'guarded-combined90-slide.f32').read_bytes()
 assert H(b)==a['combinedPositionSHA'] or (mode=='fixed' and H(b)==a['combinedSHA'])
 V[mode]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S
'''+src[end:]
# Fix manifest key for fixed group, retain old planes.
src=src.replace("assert H(b)==a['combinedPositionSHA'] or (mode=='fixed' and H(b)==a['combinedSHA'])","assert H(b)==a.get('combinedPositionSHA',a.get('combinedSHA'))")
src=src.replace("p=D/f'contact-planes90-{m}.npz'","p=D/f'extra-contact-planes1030-{m}.npz'")
src=src.replace("Path('research/20261231-1000/contact-plane-summary1000.json')","Path('research/20261231-1030/extra-contact-plane-summary1030.json')")
exec(compile(src,'source-bone-planes1000','exec'))
