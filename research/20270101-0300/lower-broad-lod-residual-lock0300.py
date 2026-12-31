"""All remaining broad reciprocal nearest witnesses; retain all prior locks."""
from pathlib import Path
import numpy as np,json
from scipy.spatial import cKDTree
G=Path('../grid0300');P=Path('../grid0200/lower-raw');k='v59TrapLower'
X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F0=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
z=np.load(G/'lower-lod-broad-next0300.npz');prior=set(json.load(open(G/'lower-lod-broad-lock0300.json'))['sourceVertices'])
parents=set();focus=set();rows=[]
for a in [30,60,90,171]:
 r=json.load(open(G/f'lower-lod-broad-next-a{a}-0300-recip-muscles0300.json'));p=set(r['rawNearestParents']);q=set(r['lodNearestParents']);parents.update(p|q);focus.update(F0[sorted(p|q)].ravel().tolist());focus.update(z['sourceVertexIds'][z['faces'][np.isin(z['retainedFaceIds'],list(q))]].ravel().tolist());rows.append(dict(angle=a,rawParents=len(p),lodParents=len(q),summary=r.get('summary')))
lock={i for ll in cKDTree(X).query_ball_point(X[sorted(focus)],2.5)for i in ll}|prior
r=dict(sourceVertices=sorted(lock),residualParents=len(parents),priorLocks=len(prior),additionalLocks=len(lock-prior),sourcePadMm=2.5,rows=rows,releaseReady=False)
(G/'lower-lod-broad-residual-lock0300.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='sourceVertices'})
