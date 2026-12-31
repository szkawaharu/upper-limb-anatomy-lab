"""All82 point-level before/after against exact projected mathematical
initializer, not an accepted body. Identical source vertex IDs. Compare
independent decoded signed-depth criteria, not complete contact clearance."""
from pathlib import Path
import sys
src=Path('research/20261231-1030/audit-bone-delta1030.py').read_text()
# Replace only exact baseline-read lines.
old=""" baseline=next(r for r in json.load(open('research/20261231-1000/'+manifest))['rows'] if r['mode']==mode)
 p=D/('combined90-fixed.f32' if mode=='fixed' else 'guarded-combined90-slide.f32')
 b=p.read_bytes();assert H(b)==baseline['combinedPositionSHA'];V[name]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S"""
new=""" baseline=json.load(open(Path('../grid1100')/f'initial-hom-{mode}-h8-c0.3.json'))
 p=Path('../grid1100')/f'initial-hom-{mode}-h8-c0.3.f32'
 b=p.read_bytes();assert H(b)==baseline['combinedSHA'];V[name]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S"""
assert old in src;src=src.replace(old,new)
src=src.replace("D/'coupled1030'/(name+'.json')","Path('../grid1100')/(name+'-combined.json')").replace("D/'coupled1030'/(name+'.f32')","Path('../grid1100')/(name+'.f32')").replace("D/'coupled1030'/('bone-delta-'+","Path('../grid1130')/('bone-vs-initial-'+")
exec(compile(src,'independent-before-after-bone','exec'))
