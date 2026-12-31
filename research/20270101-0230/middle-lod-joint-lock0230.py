"""Simultaneous 135-degree feedback: preserve middle source triangles
that contacted exact raw lower under the same ambient charts and
freeze all new/lost LOD pair witness neighborhoods. No owner added."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
G=Path('../grid0230');D=Path('../grid1400');P=D/'neighbor-raw1430';k='v59TrapMiddle';H=lambda b:hashlib.sha256(b).hexdigest()
V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
R=D/'middle-shoulder-gap-b0130-hybrid-part';rr=json.load(open(R/'receipt.json'));pa=np.fromfile(R/'middle-parents.bin','<u4');assert H(pa.tobytes())==rr['parentSHA'];p=np.fromfile(G/'trap-three-high/middle-lower-raw-pairs.u32','<u4').reshape(-1,2);raw=set(pa[p[:,0]].tolist())
q=json.load(open(G/'trap-three-lod-high0230.json'));s=next(x for x in q['rows']if x['pair']==['middle','lower']);new={x[0]for x in s['addedIdentities']};lost={x[0]for x in s['removedIdentities']};focus=set(F[sorted(raw|new|lost)].ravel());z=np.load(G/'middle-lod-c0230.npz');focus.update(z['sourceVertexIds'][z['faces'][np.isin(z['retainedFaceIds'],list(new|lost))]].ravel())
old=set(json.load(open(G/'middle-lod-lock-c0230.json'))['sourceVertices']);tree=cKDTree(V);locked={i for ll in tree.query_ball_point(V[sorted(focus)],.85)for i in ll}|old
r=dict(scope=__doc__,sourceVertices=sorted(locked),rawContactParents=len(raw),newParents=len(new),lostParents=len(lost),sourcePadMm=.85,priorLocks=len(old),lockedVertices=len(locked),releaseReady=False);(G/'middle-lod-lock-d0230.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='sourceVertices'})
