"""Middle trapezius neutral and measured135 current raw contact parent
locks. Preserve source pin IDs and geometry; no inferred attachment."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,subprocess,sys
from scipy.spatial import cKDTree
G=Path('../grid0230');P=Path('../grid1400/neighbor-raw1430');D=Path('../grid1400');k='v59TrapMiddle';H=lambda b:hashlib.sha256(b).hexdigest();F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3)
r=json.load(gzip.open(G/'middle-lod-identity0230-neutral-contact0230.json.gz','rt'));assert r['totals']['newPairs']==0
neutral=set(x for row in r['rows']for x in row['rawSourceContactFaceIds']);out=G/'middle-raw-self-pairs.u32';b=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(P/(k+'-rawAtlas.bin')),str(P/(k+'-faces.bin')),'self',str(out)],text=True));selfP=np.fromfile(out,'<u4').reshape(-1,2);assert len(selfP)==b['exactCandidates'];neutral.update(selfP.ravel().tolist())
tag='middle-shoulder-gap-b0130-hybrid';A=D/(tag+'-part');rr=json.load(open(A/'receipt.json'));pa=np.fromfile(A/'middle-parents.bin','<u4');assert H(pa.tobytes())==rr['parentSHA']and H(F.tobytes())==rr['sourceFacesSHA'] and H(V.tobytes())==rr['sourceAtlasSHA']
dynamic=set()
for p in (Path('../grid0130')/(tag+'-actual-audit')).glob('*-pairs.u32'):
 a=np.fromfile(p,'<u4').reshape(-1,2);dynamic.update(pa[a[:,0]].tolist())
 if p.name=='self-pairs.u32':dynamic.update(pa[a[:,1]].tolist())
focus=np.unique(F[sorted(neutral|dynamic)]);tree=cKDTree(V);pad=float(sys.argv[1]);locked={i for ll in tree.query_ball_point(V[focus],pad)for i in ll}
q=dict(scope=__doc__,sourceVertices=sorted(locked),radiusMm=pad,neutralContactParents=len(neutral),dynamicBroadContactParents=len(dynamic),focusVertices=len(focus),lockedVertices=len(locked),releaseReady=False);(G/'middle-lod-lock-a0230.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='sourceVertices'})
