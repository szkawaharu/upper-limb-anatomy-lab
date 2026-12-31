"""Finite actual archived intermediate rig replay, not a continuous contact
certificate. Compare OLD vs seam field interpolation with same exact
material support and source pins; both fields derive from their measured
90 and 135 endpoints, use actual rig/stock other muscle buffers at poses."""
from pathlib import Path
import json,hashlib,numpy as np,sys
from fractions import Fraction
D=Path('../grid1400');G=Path('../grid0330');P=Path('/tmp/stock-grid0030');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));assert r['allPassed']and len(r['source'])==17
z0=np.load(D/'lower-smooth-ambient-a90-h16-rank00200.npz');V=z0['field'];angles=[134.5,134.5625,134.625,134.6875,134.75,134.8125,134.875,134.9375]
for a in angles:
 p=next(x for x in r['poses']if x['angle']==a);rows=[]
 for v in r['source']:
  k=v['id']
  if k=='v59TrapLower':continue
  def check(f,base,typ):
   q=base/f['name'];b=q.read_bytes();assert H(b)==f['sha'];return dict(path=str(q),hash=f['sha'],dtype=typ)
  ff=check(v['files']['faces'],P/'reference','<u4');N=Path(ff['path']).stat().st_size//12;pa=np.arange(N,dtype='<u4');pn=G/f'lower-intermediate-{k}-parents.u32';pa.tofile(pn)
  files=dict(faces=ff,parents=dict(path=str(pn),hash=H(pa.tobytes()),dtype='<u4'),positions=check(p['files'][k],P,'<f4'),source=check(v['files']['rest'],P/'reference','<f4'),**{'source-faces':ff})
  rows.append(dict(id=k,kind='stock',muscle=k,angles=[a],sourceUnits='world',files=files))
 q=dict(scope=__doc__,angle=a,rig=p['meta']['bones'],neighbors=rows,releaseReady=False);(G/f'lower-seam-intermediate-neighbors-{a:.10g}.json').write_text(json.dumps(q,indent=2))
 # float evaluations match the linear coefficient mathematical model up to rounding; separately certify actual finite field and exact pins/owners.
 frac=Fraction(str(a-90))/45;t=float(frac)
 for kind,seed in [('old','lower-scapula-gap-a0200'),('interguard2','lower-visible-seam-a171-interguard2-0330')]:
  z=np.load(D/(seed+'.npz'));assert np.array_equal(z['lo'],z0['lo'])and np.array_equal(z['n'],z0['n'])and z['step']==z0['step'] and np.array_equal(z['pinTrunk'],z0['pinTrunk'])
  Y=V.copy();Y+=(z['field']-V)*t;assert np.array_equal(Y[z['pinTrunk']],z['field'][z['pinTrunk']])
  tag=f'lower-seam-intermediate-{kind}-a{a:.10g}-0330';f=D/(tag+'.npz');
  if f.exists() and kind=='old':continue
  np.savez_compressed(f,lo=z['lo'],n=z['n'],step=z['step'],field=Y,referenceRotation=np.eye(3),pinTrunk=z['pinTrunk'])
  print(tag,H(f.read_bytes()),flush=True)
