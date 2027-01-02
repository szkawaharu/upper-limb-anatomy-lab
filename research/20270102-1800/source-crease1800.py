"""Independent source-planar child fold diagnostic. Compare original source
plane with decoded candidate and prior saved summary; no prior rejected
geometry is used as a seed. Not actual display acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');G=Path('../grid1800');P=D/(sys.argv[1]+'-parts');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));assert r['allShapeAndOwnersPassed']
def read(path,t,sha,d=3):
 b=path.read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,d)
rows=[]
for q in r['rows']:
 k=q['id'];F=read(P/f'{k}-faces.bin','<u4',q['facesSHA']);X=read(P/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);P0=read(P/f'{k}-parents.bin','<u4',q['parentSHA'],1).ravel();V=read(P/f'{k}-decoded.bin','<f8',q['decodedSHA']);E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);fr=np.repeat(np.arange(len(F)),3);o=np.lexsort((E[:,1],E[:,0]));E=E[o];fr=fr[o];assert np.all(E[::2]==E[1::2]);adj=fr.reshape(-1,2);adj=adj[P0[adj[:,0]]==P0[adj[:,1]]]
 def angle(Z):
  A=Z[F];N=np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]);N/=np.linalg.norm(N,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',N[adj[:,0]],N[adj[:,1]]),-1,1)))
 a=angle(X);b=angle(V);assert a.max(initial=0)<.001;rows.append(dict(muscle=k,sourcePlanarEdges=len(adj),sourceMaxDeg=float(a.max(initial=0)),candidateAtLeast10=int((b>=10).sum()),candidateMaxDeg=float(b.max(initial=0)),candidateMeanDeg=float(b.mean())))
report=dict(scope=__doc__,rows=rows,releaseReady=False);(G/(sys.argv[1]+'-source-crease.json')).write_text(json.dumps(report,indent=2));print(report)
