"""Lock source vertices implicated by unresolved swept contact, recertify
shape and swept separation at this fixed pose. No contact tolerance waiver."""
from pathlib import Path
import json,numpy as np,subprocess,sys
O=Path('work0830/results');D=O/'guard-final';L=O/'lift';k='v60DeltMid';F=np.fromfile(L/f'{k}-faces.u32','<u4').reshape(-1,3);Q=np.fromfile(L/f'{k}-groupLift.f32','<f4').reshape(-1,3);tag=sys.argv[1]
for it in range(5):
 d=json.load(open(D/f'swept-{tag}'/'receipt.json'));bad=[r for r in d['rows']if r['unresolvedPairs']]
 if not bad:print('PASS',tag,flush=True);break
 y=np.fromfile(D/f'{tag}.f32','<f4').reshape(-1,3);ids=set()
 for r in bad:
  for i,j in r['unresolvedPairs']:
   ids.update(map(int,F[i]))
   if r['part']==k:ids.update(map(int,F[j]))
 ids=np.array(sorted(ids),int);y[ids]=Q[ids];nextTag='sweepfix'+str(it);y.tofile(D/f'{nextTag}.f32');print('LOCK',it,tag,len(ids),flush=True)
 subprocess.run([sys.executable,'work0830/guard-swept-lock0830.py',nextTag],check=True)
 tag=nextTag+'-strict';subprocess.run([sys.executable,'work0830/guard-swept-contact0830.py',tag],check=True)
(D/'sweepfix-final-tag.txt').write_text(tag+'\n')
