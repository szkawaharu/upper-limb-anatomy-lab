"""Identity-only lattice file for deterministic exact source partition.
No actual pose, no altered source coordinate."""
from pathlib import Path
import numpy as np,json,hashlib,sys
G=Path('../grid0700');tag=sys.argv[1]if len(sys.argv)>1 else 'lat135-g0-nested-active0800';z=np.load(G/(tag+'-scaffold.npz'))
if tag.endswith('coupled-fixed0800'):c=int(sys.argv[2]);s=str(c);groups=[c]
else:c=0;s='';groups=list(range(7))
lo=z['lo'+s];n=z['n'+s];Y=np.indices(tuple(n)).reshape(3,-1).T*3.+lo
p=G/(f'lat135-g{c}-h3-source-lattice0800.npz');np.savez_compressed(p,lo=lo,n=n,step=3.,sourceIndices=z['sourceIndices'+s],field=Y)
p.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,group=c,sourceGroups=groups,mode='fixed',phase=[0,0,0],fieldSHA=hashlib.sha256(Y.tobytes()).hexdigest(),releaseReady=False),indent=2));print(lo,n,len(z['sourceIndices'+s]))
