"""Retry source display LOD with exact new-contact witness neighborhood.
Preserve earlier source locks and actual model owner identities."""
from pathlib import Path
import numpy as np,json,gzip,sys
from scipy.spatial import cKDTree
G=Path('../grid0230');P=Path('../grid1400/neighbor-raw1430');k='v59TrapMiddle';V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
tag=sys.argv[1];q=json.load(gzip.open(G/(tag+'-neutral-contact0230.json.gz'),'rt'));focus={i for a in q['rows']for w in a['newWitnesses']for p in ['sourceVertices','lodSourceVertices']for i in w[p]}
old=set(json.load(open(sys.argv[2]))['sourceVertices']);tree=cKDTree(V);near={i for ll in tree.query_ball_point(V[sorted(focus)],1.0)for i in ll};near.update(old)
r=dict(scope=__doc__,sourceVertices=sorted(near),priorLocks=len(old),witnessVertices=len(focus),radiusMm=1.0,lockedVertices=len(near),releaseReady=False);(G/(sys.argv[3]+'.json')).write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='sourceVertices'})
