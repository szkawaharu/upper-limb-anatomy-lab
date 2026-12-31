"""Recreate checksum-verified raw source and LOD source inputs for exact
field-lattice partition, not a replacement for original atlas."""
from pathlib import Path
import numpy as np,json,hashlib,shutil
from fractions import Fraction as Q
R=Path('research/20270101-0300');R0=Path('research/20270101-0200');P=Path('../grid0200/lower-raw');G=Path('../grid0230');D=Path('../grid1400');C=G/'lower-neutral-ci-source';P.mkdir(exist_ok=True,parents=True);D.mkdir(exist_ok=True,parents=True)
S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open('research/20270101-0230/lower-neutral-payload-manifest0230.json'));X=np.fromfile(C/'raw.f64','<f8').reshape(-1,3);F=np.fromfile(C/'faces.u32','<u4').reshape(-1,3);assert H(X.tobytes())==m['sourceAtlasSHA'] and H(F.tobytes())==m['sourceFaceSHA']
def world(v):
 a,b,c=[Q(float(x))for x in v];return [float(-(a+14)*S),float(Q(17,10)+(c-1341)*S),float((b+72)*S+Q(2,25))]
V=np.array([world(v)for v in X],'<f8');assert H(V.tobytes())==m['sourceWorldSHA']
for name,a in [('rawAtlas',X),('faces',F),('rest64',V)]:a.tofile(P/('v59TrapLower-'+name+'.bin'))
shutil.copyfile(R0/'lower-raw-source-receipt0200.json',P/'receipt.json')
for a in [30,60,90,171]:
 tag=f'lower-smooth-ambient-a{a}-h16-rank00200'
 for suffix in ['.npz','-exact-material.json','-exact-monotone.json']:
  name=tag+suffix;shutil.copyfile(R/name,D/name)
print('All four broad exact source/field files restored')
