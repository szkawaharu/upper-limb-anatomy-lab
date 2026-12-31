"""Source-relative signed distance guide for upper-trapezius points
near the actual displayed middle split. Upper source reserve retained;
additional depth only. Numerical directional guide, no exact clearance."""
from pathlib import Path
import numpy as np,json,gzip,sys,hashlib,importlib.util
D=Path('../grid1400');G=Path('../grid0100');S=.00555;tag=sys.argv[1];P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));ns=json.load(open(G/'upper-h3-edges-neighbors0100.json'));u=next(x for x in ns['neighbors']if x['muscle']=='v59TrapMiddle')
H=lambda b:hashlib.sha256(b).hexdigest()
def rd(p,t,h,dim=3):
 b=p.read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,dim)
def nbr(k):
 a=u['files'][k];return rd(Path(a['path']),a['dtype'],a['hash'])
X0=rd(P/'trap-source-mm.bin','<f8',q['sourceMmSHA']);Y0=rd(P/'trap-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(P/'trap-faces.bin','<u4',q['facesSHA'])
U=nbr('positions').astype(float)/S;UF=nbr('faces');U0=nbr('source').astype(float);F0=nbr('source-faces');assert u['sourceUnits']=='atlas';U0=np.c_[-(U0[:,0]+14),1.7/S+U0[:,2]-1341,U0[:,1]+72+.08/S]
# Keep actual observed contact neighborhood and neighboring triangles only.
ledger=json.load(gzip.open(G/(tag+'-actual-audit')/(u['id']+'-ledger.json.gz')))
w=ledger['witnesses'];assert w
faces=np.unique([x['childA']for x in w]);pt=np.unique(F[faces]);bounds=np.array([Y0[pt].min(0)-3,Y0[pt].max(0)+3]);sel=np.flatnonzero(((Y0[F].min(1)<=bounds[1])&(Y0[F].max(1)>=bounds[0])).all(1));ids=np.unique(F[sel]);edges=np.unique(np.sort(F[sel][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
X=np.vstack([X0[ids],X0[F[sel]].mean(1),X0[edges].mean(1)]);Y=np.vstack([Y0[ids],Y0[F[sel]].mean(1),Y0[edges].mean(1)])
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(U0,F0)as M:ds,_,_,fs,_=M.query(X,threads=4)
with nd.Mesh(U,UF)as M:dp,fi,bc,fp,_=M.query(Y,threads=4)
reserve=np.maximum(-ds,0);extra=np.maximum(-dp,0)-reserve;rel=Y-np.einsum('ij,ijk->ik',bc,U[UF[fi]]);r=np.linalg.norm(rel,axis=1);nr=rel/np.maximum(r[:,None],1e-30)*np.sign(dp)[:,None]
good=(fs==0)&(fp==0)&(r>1e-10)&(extra>.002)
rows=[];seen=set();cap=int(sys.argv[2])if len(sys.argv)>2 else 300
for i in np.argsort(-extra):
 if not good[i]:continue
 b=tuple(np.floor(X[i]/.65).astype(int))
 if b in seen:continue
 seen.add(b);d=nr[i]*min(max(extra[i]-.001,.004),.30)
 rows.append(dict(source=X[i].tolist(),current=Y[i].tolist(),safeDelta=d.tolist(),safeAlpha=1.,weight=float((extra[i]+.002)**1.3),sourceDepthMm=float(reserve[i]),posedDepthMm=float(max(-dp[i],0)),additionalDepthMm=float(extra[i])))
 if len(rows)>=cap:break
out=dict(scope=__doc__,candidate=tag,middleNeighbor=u['id'],rows=rows,sampleCount=len(X),sourceInside=int((ds<0).sum()),poseInside=int((dp<0).sum()),badAbove0p01=int((extra>.01).sum()),badAbove0p05=int((extra>.05).sum()),maxExtraMm=float(extra.max(initial=0)),maxDepthMm=float(np.maximum(-dp,0).max()),uncertain=int(((fs!=0)|(fp!=0)).sum()),boundsMm=bounds.tolist(),releaseReady=False)
(G/'upper-h3-edges-depth-guide0100.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='rows'},'guide',len(rows))
