"""Merge two successful isolated native render groups for the unchanged
independent six-upload/18-frame verification. Copies raw PNGs only;
each group's receipt must agree on payload uploads and guard; palettes may differ between runner processes."""
import json,sys,shutil
from pathlib import Path
A,B,O=map(Path,sys.argv[1:]);O.mkdir(parents=True,exist_ok=True)
rows=[]
for p,n,y in [(A,10,{45,90}),(B,8,{315,0})]:
 r=json.load(open(p/'receipt.json'));w=json.load(open(p/'watchdog.json'))
 assert r['complete'] and not r['releaseReady'] and not r['errors'] and w['state']=='renderer-exited-zero'
 assert len(r['frames'])==n and {x['yaw']for x in r['frames']}==y
 for f in r['frames']:
  assert (p/(f['name']+'.png')).is_file()
  assert not (O/(f['name']+'.png')).exists()
  shutil.copy2(p/(f['name']+'.png'),O/(f['name']+'.png'))
 rows.append((r,w))
a,wa=rows[0];b,wb=rows[1]
assert a['uploads']==b['uploads']
a['legendByFrame']={f['name']:z['legend'] for z in [a,b] for f in z['frames']}
a['frames']+=b['frames'];assert len(a['frames'])==18 and len({f['name']for f in a['frames']})==18
a['scope']+=' Split candidate-first render, exact identical uploads; per-frame group palettes retained.'
(O/'receipt.json').write_text(json.dumps(a,indent=2));(O/'watchdog.json').write_text(json.dumps(dict(state='renderer-exited-zero',groups=[wa,wb]),indent=2))
