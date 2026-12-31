"""Lock original source neighborhoods around new exact self contacts.
Do not move or add source vertices; this is a display-only retry."""
from pathlib import Path
import numpy as np,json,sys
from scipy.spatial import cKDTree
G=Path('../grid0200');P=G/'lower-raw';k='v59TrapLower';V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);r=json.load(open(G/'lower-lod-exact-self0200.json'));assert r['sourceSeparatedNewSelfPairs']==len(r['newWitnesses']);z=np.load(G/'lower-display-lod-link0200.npz');A=z['sourceVertexIds'][z['faces']];focus=np.unique(np.r_[F[np.array([a['sourceParentFaces']for a in r['newWitnesses']]).ravel()].ravel(),A[np.array([a['childFaces']for a in r['newWitnesses']]).ravel()].ravel()])
tree=cKDTree(V);radius=float(sys.argv[1]);near=set(i for l in tree.query_ball_point(V[focus],radius)for i in l);f=G/'lower-lod-contact-lock0200.json'
if f.exists():near.update(json.load(open(f))['sourceVertices'])
q=dict(scope=__doc__,sourceVertices=sorted(near),radiusMm=radius,focusVertices=len(focus),lockedVertices=len(near));f.write_text(json.dumps(q,indent=2));print(q['lockedVertices'])
