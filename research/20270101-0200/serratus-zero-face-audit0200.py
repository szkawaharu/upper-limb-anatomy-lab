"""Diagnostic only: exact binary STL coordinates, zero-area source
faces and incidence before/after excluding them. No source mutation."""
import json,hashlib,numpy as np
from pathlib import Path
G=Path('../grid0200');P=Path('/tmp/atlas0530/FMA13398.stl');b=P.read_bytes();sha=hashlib.sha256(b).hexdigest();expected=next(r['sha256']for r in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']if r['id']=='FMA13398');assert sha==expected
N=int.from_bytes(b[80:84],'little');assert len(b)==84+50*N
dt=np.dtype([('norm','<f4',(3,)),('corners','<f4',(3,3)),('flag','<u2')]);x=np.frombuffer(b[84:],dt);V,inv=np.unique(x['corners'].reshape(-1,3),return_inverse=True,axis=0);F=inv.reshape(-1,3);A=V[F].astype(float);repeated=(F[:,0]==F[:,1])|(F[:,1]==F[:,2])|(F[:,2]==F[:,0]);zero=np.all(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0])==0,axis=1);assert np.all(zero[repeated])
def audit(F):
 e=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);s=np.sort(e,axis=1);E,ix,c=np.unique(s,axis=0,return_inverse=True,return_counts=True);orientation=np.where(e[:,0]<e[:,1],1,np.where(e[:,0]>e[:,1],-1,0));d=np.bincount(ix,weights=orientation)
 return dict(faces=len(F),edges=len(E),edgeIncidence={int(k):int(v)for k,v in zip(*np.unique(c,return_counts=True))},directedImbalance=int(np.count_nonzero(d)),loops=int((E[:,0]==E[:,1]).sum()),firstImbalancedEdges=V[E[d!=0][:12]].tolist())
q=dict(scope=__doc__,sourceSHA=sha,rawFaces=N,exactVertices=len(V),repeatedCornerFaces=int(repeated.sum()),zeroAreaFaces=int(zero.sum()),zeroAreaDistinctCornerFaces=int((zero&~repeated).sum()),zeroAreaFaceIndices=np.flatnonzero(zero).tolist(),source=audit(F),nonzeroDiagnostic=audit(F[~zero]),releaseReady=False)
(G/'serratus-zero-face-audit0200.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k not in ['zeroAreaFaceIndices','source','nonzeroDiagnostic']});print(q['source']);print(q['nonzeroDiagnostic'])
