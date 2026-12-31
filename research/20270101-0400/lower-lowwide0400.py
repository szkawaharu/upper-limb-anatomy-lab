"""Finite analytic source rig replay matched at earlier actual anchors, not a continuous contact
certificate. Compare OLD vs seam field interpolation with same exact
material support and source pins; both fields derive from their measured
90 and 135 endpoints, use actual rig/stock other muscle buffers at poses."""
from pathlib import Path
import json,hashlib,numpy as np,sys
from fractions import Fraction
D=Path('../grid1400');G=Path('../grid0400');P=Path('/tmp/stock-lowwide0400');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));assert r['allPassed']and len(r['source'])==17
angles=[15,45,75];tags={0:'lower-identity-field0400',30:'lower-scapula-gap-a30-0300',60:'lower-scapula-gap-a60-0300',90:'lower-smooth-ambient-a90-h16-rank00200'}
for a in angles:
 p=next(x for x in r['poses']if x['angle']==a);rows=[]
 for v in r['source']:
  k=v['id']
  if k=='v59TrapLower':continue
  def check(f,base,typ):
   q=base/f['name'];b=q.read_bytes();assert H(b)==f['sha'];return dict(path=str(q),hash=f['sha'],dtype=typ)
  ff=check(v['files']['faces'],P/'reference','<u4');N=Path(ff['path']).stat().st_size//12;pa=np.arange(N,dtype='<u4');pn=G/f'lower-lowwide-{k}-parents.u32';pa.tofile(pn)
  files=dict(faces=ff,parents=dict(path=str(pn),hash=H(pa.tobytes()),dtype='<u4'),positions=check(p['files'][k],P,'<f4'),source=check(v['files']['rest'],P/'reference','<f4'),**{'source-faces':ff})
  rows.append(dict(id=k,kind='stock',muscle=k,angles=[a],sourceUnits='world',files=files))
 q=dict(scope=__doc__,angle=a,rig=p['meta']['bones'],neighbors=rows,releaseReady=False);(G/f'lower-lowwide-neighbors-{a:.10g}.json').write_text(json.dumps(q,indent=2))
 # float evaluations match the linear coefficient mathematical model up to rounding; separately certify actual finite field and exact pins/owners.
 lo=30*(a//30);hi=lo+30;z0=np.load(D/(tags[lo]+'.npz'));V=z0['field'];t=float(Fraction(str(a-lo))/30)
 for kind,seed in [('raw',tags[hi])]:
  z=np.load(D/(seed+'.npz'));assert np.array_equal(z['lo'],z0['lo'])and np.array_equal(z['n'],z0['n'])and z['step']==z0['step'] and np.array_equal(z['pinTrunk'],z0['pinTrunk'])
  Y=V.copy();Y+=(z['field']-V)*t;assert np.array_equal(Y[z['pinTrunk']],z['field'][z['pinTrunk']])
  tag=f'lower-lowwide-{kind}-a{a:.10g}-0400';f=D/(tag+'.npz');
  if f.exists() and kind=='old':continue
  np.savez_compressed(f,lo=z['lo'],n=z['n'],step=z['step'],field=Y,referenceRotation=np.eye(3),pinTrunk=z['pinTrunk'])
  print(tag,H(f.read_bytes()),flush=True)
