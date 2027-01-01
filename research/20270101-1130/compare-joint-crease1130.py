"""Exact decoded same material H6 topology: prior rejected broad source fit
versus independent joint-contact solution. Source-planar fold diagnostics,
not actual visual/continuous or clinical qualification."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');G=Path('../grid1130');R=Path('research/20270101-1100');tag=sys.argv[1];P=D/(tag+'-parts');B=G/'prior-native-payload';H=lambda b:hashlib.sha256(b).hexdigest();new=json.load(open(P/'receipt.json'));assert new['allShapeAndOwnersPassed'];prior=json.load(open(R/'shared-contour-sourcefit1100-parts-receipt.json'));m=json.load(open(B/'manifest.json'));assert m==json.load(open(R/'contour-fit-native-manifest1100.json'))
def r(p,t,h,d=3):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
rows=[]
for q in new['rows']:
 k=q['id'];old=next(x for x in prior['rows']if x['id']==k);a=next(x for x in m['rows']if x['mode']=='delt-clear135'and x['kind']==k);F=r(P/f'{k}-faces.bin','<u4',q['facesSHA']);assert q['facesSHA']==old['facesSHA']==a['facesSHA']and q['sourceMmSHA']==old['sourceMmSHA']and q['parentSHA']==old['parentSHA'];X=r(P/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);pa=r(P/f'{k}-parents.bin','<u4',q['parentSHA'],1).ravel();Y=r(P/f'{k}-decoded.bin','<f8',q['decodedSHA']);V=r(B/a['hi'],'<f4',a['highSHA']).astype(float)+r(B/a['lo'],'<f4',a['lowSHA']).astype(float);assert H(V.tobytes())==old['decodedSHA']==a['decodedSHA']
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);fr=np.repeat(np.arange(len(F)),3);o=np.lexsort((E[:,1],E[:,0]));E=E[o];fr=fr[o];assert np.all(E[::2]==E[1::2]);adj=fr.reshape(-1,2);i=pa[adj[:,0]]==pa[adj[:,1]];adj=adj[i];edge=E[::2][i]
 def angle(Z):
  A=Z[F];N=np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]);N/=np.linalg.norm(N,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',N[adj[:,0]],N[adj[:,1]]),-1,1)))
 a0=angle(V);a1=angle(Y);src=angle(X);assert src.max(initial=0)<1e-3
 rows.append(dict(muscle=k,sourcePlanarEdges=len(adj),sourceMaxDeg=float(src.max(initial=0)),priorAtLeast10=int((a0>=10).sum()),newAtLeast10=int((a1>=10).sum()),newThresholdCrossings=int(((a0<10)&(a1>=10)).sum()),oldThresholdCleared=int(((a0>=10)&(a1<10)).sum()),existingWorsenedOver1=int(((a0>=10)&(a1>a0+1)).sum()),existingImprovedOver1=int(((a0>=10)&(a1<a0-1)).sum()),maxBeforeDeg=float(a0.max(initial=0)),maxAfterDeg=float(a1.max(initial=0)),meanBeforeDeg=float(a0.mean()),meanAfterDeg=float(a1.mean()),maxIncreaseDeg=float((a1-a0).max(initial=0))))
report=dict(scope=__doc__,tag=tag,rows=rows,releaseReady=False);(G/(tag+'-crease-comparison.json')).write_text(json.dumps(report,indent=2));print(report)
