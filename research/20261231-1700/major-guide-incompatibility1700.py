"""Necessary common-map stock-guide mismatch witnesses. A map with
singular upper bound 2 over a convex ambient domain is 2-Lipschitz.
Once middle source points are kept fixed to audited positions, any
rhomboid guide that violates that upper bound must move by at least
the excess. Stock guide is not a clinical target and this is only
a lower bound from nearest actual source witnesses."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
D=Path('../grid1400');G=Path('../grid1700');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));p=next(x for x in sr['source']if x['id']=='v58RhomboidMajor');pose=next(x for x in sr['poses']if x['angle']==105);r=json.load(open(D/'middle-last-local-h2-1600-combined-adaptive1630-part/receipt.json'));M=D/'middle-last-local-h2-1600-combined-adaptive1630-part'
def rd(p,t,sha=None):
 b=p.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,t)
X=rd(P/'v58RhomboidMajor-rest64.bin','<f8').reshape(-1,3)/S;par=rd(P/'v58RhomboidMajor-parent.bin','<u4');c=rd(R/'reference'/p['files']['rest']['name'],'<f4',p['files']['rest']['sha']).reshape(-1,3).astype(float)/S;q=rd(R/pose['files']['v58RhomboidMajor']['name'],'<f4',pose['files']['v58RhomboidMajor']['sha']).reshape(-1,3).astype(float)/S;guide=X+q[par]-c[par]
A=rd(M/'middle-source-mm.bin','<f8',r['sourceMmSHA']).reshape(-1,3);B=rd(M/'middle-decoded.bin','<f8',r['decodedSHA']).reshape(-1,3)/S;tree=cKDTree(A)
# nearest Euclidean source neighbors, plus samples close in source and
# guide far apart. This only underestimates the actual necessary mismatch.
dist,idx=tree.query(X,k=48);rt=np.linalg.norm(guide[:,None,:]-B[idx],axis=2);over=rt-2*dist;bestidx=over.argmax(1);lb=np.maximum(over.max(1),0);wit=[]
for i in np.argsort(-lb)[:16]:
 j=int(idx[i,bestidx[i]]);wit.append(dict(majorIndex=int(i),middleIndex=j,sourceMajorMm=X[i].tolist(),sourceMiddleMm=A[j].tolist(),majorGuideMm=guide[i].tolist(),frozenMiddleMm=B[j].tolist(),sourceDistanceMm=float(np.linalg.norm(X[i]-A[j])),targetDistanceMm=float(np.linalg.norm(guide[i]-B[j])),minimumDeviationMm=float(lb[i])))
rec=dict(scope=__doc__,rawPoints=len(X),fixedMiddlePoints=len(A),neighbors=48,violatingPoints=int((lb>1e-6).sum()),minimumRMSDeviationMm=float(np.sqrt(np.mean(lb*lb))),minimumMaxDeviationMm=float(lb.max()),moreThan5mm=int((lb>5).sum()),moreThan10mm=int((lb>10).sum()),moreThan20mm=int((lb>20).sum()),witnesses=wit,releaseReady=False);(G/'major-guide-incompatibility1700.json').write_text(json.dumps(rec,indent=2));print({k:v for k,v in rec.items()if k not in ['scope','witnesses']},flush=True)
