"""Lock existing historical upper-trapezius source contact parents,
exact registered pin faces, and measured135 raw contact parents.
No substitution of a different raw atlas surface or owner footprint."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,subprocess,sys
from scipy.spatial import cKDTree
G=Path('../grid0230');P=Path('../grid1400/trap');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();F=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);V=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3)
r=json.load(gzip.open(G/'upper-lod-identity0230-neutral-contact0230.json.gz','rt'));assert r['totals']['newPairs']==0
neutral={i for row in r['rows']for i in row['rawSourceContactFaceIds']};out=G/'upper-raw-self-pairs.u32';b=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(P/'trap-rest-mm.f64'),str(P/'trap-faces.u32'),'self',str(out)],text=True));selfP=np.fromfile(out,'<u4').reshape(-1,2);assert len(selfP)==b['exactCandidates'];neutral.update(selfP.ravel().tolist())
tag='upper-contact-h3-bidirectional-b0130';A=D/(tag+'-part');rr=json.load(open(A/'receipt.json'));pa=np.fromfile(A/'trap-parents.bin','<u4');assert H(pa.tobytes())==rr['parentSHA']and H(F.tobytes())==rr['sourceFacesSHA']and H(V.tobytes())==rr['sourceSHA']
dynamic=set()
for p in (Path('../grid0130')/(tag+'-actual-audit')).glob('*-pairs.u32'):
 a=np.fromfile(p,'<u4').reshape(-1,2);dynamic.update(pa[a[:,0]].tolist())
 if p.name=='self-pairs.u32':dynamic.update(pa[a[:,1]].tolist())
focus=np.unique(F[sorted(neutral|dynamic)]);tree=cKDTree(V);pad=float(sys.argv[1]);locked={i for ll in tree.query_ball_point(V[focus],pad)for i in ll}
q=dict(scope=__doc__,sourceVertices=sorted(locked),radiusMm=pad,neutralContactParents=len(neutral),dynamicBroadContactParents=len(dynamic),focusVertices=len(focus),lockedVertices=len(locked),releaseReady=False);(G/'upper-lod-lock-a0230.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='sourceVertices'})
