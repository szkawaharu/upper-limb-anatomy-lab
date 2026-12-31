"""Lock source-contact faces and their nearby vertices without moving
any source vertex, plus all conservative new witness neighborhoods.
Display-only source topology preservation."""
from pathlib import Path
import numpy as np,json,gzip,sys
from scipy.spatial import cKDTree
G=Path('../grid0230');P=Path('../grid0200/lower-raw');k='v59TrapLower';V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
tag=sys.argv[1];out=sys.argv[2];pad=float(sys.argv[3]);r=json.load(gzip.open(G/(tag+'-neutral-contact0230.json.gz'),'rt'))
contact=np.unique([i for x in r['rows']for i in x['rawSourceContactFaceIds']]);focus=set(F[contact].ravel().tolist())
for x in r['rows']:
 for a in x['newWitnesses']:focus.update(a['sourceVertices']);focus.update(a['lodSourceVertices'])
old=set(json.load(open('../grid0200/lower-lod-contact-lock0200.json'))['sourceVertices'])
for prev in sys.argv[4:]:old.update(json.load(open(prev))['sourceVertices'])
tree=cKDTree(V);near={i for ll in tree.query_ball_point(V[sorted(focus)],pad)for i in ll};near.update(old)
q=dict(scope=__doc__,sourceVertices=sorted(near),protectedSourceContactFaces=len(contact),focusVertices=len(focus),radiusMm=pad,previousLocks=len(old),lockedVertices=len(near));(G/(out+'.json')).write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='sourceVertices'})
