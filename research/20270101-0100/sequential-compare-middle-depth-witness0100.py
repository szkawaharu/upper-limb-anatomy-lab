"""Identical source-sampled upper-to-middle depth reserve before/after
correction; not exact triangle parent or total volume clearance."""
from pathlib import Path
import json,gzip,numpy as np,sys,importlib.util,hashlib
D=Path('../grid1400');G=Path('../grid0100');S=.00555;base,tag=sys.argv[1:3];ns=json.load(open(G/'upper-h3-edges-neighbors0100.json'));u=next(x for x in ns['neighbors']if x['muscle']=='v59TrapMiddle');H=lambda b:hashlib.sha256(b).hexdigest()
def rd(p,t,h,dim=3):b=p.read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,dim)
def get(t):
 P=D/(t+'-part');q=json.load(open(P/'receipt.json'));return rd(P/'trap-source-mm.bin','<f8',q['sourceMmSHA']),rd(P/'trap-decoded.bin','<f8',q['decodedSHA'])/S,rd(P/'trap-faces.bin','<u4',q['facesSHA'])
X,A,F=get(base);XX,B,FF=get(tag);assert np.array_equal(X,XX)and np.array_equal(F,FF)
q=json.load(gzip.open(G/(base+'-actual-audit')/(u['id']+'-ledger.json.gz')));pts=np.unique(F[np.unique([x['childA']for x in q['witnesses']])]);bounds=(A[pts].min(0)-3,A[pts].max(0)+3);sel=np.flatnonzero(((A[F].min(1)<=bounds[1])&(A[F].max(1)>=bounds[0])).all(1));ids=np.unique(F[sel]);edges=np.unique(np.sort(F[sel][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def sample(v):return np.vstack([v[ids],v[F[sel]].mean(1),v[edges].mean(1)])
X=sample(X);A=sample(A);B=sample(B)
def read(k):
 a=u['files'][k];return rd(Path(a['path']),a['dtype'],a['hash'])
U=read('positions')/S;UF=read('faces');U0=read('source');F0=read('source-faces');assert u['sourceUnits']=='atlas';U0=np.c_[-(U0[:,0]+14),1.7/S+U0[:,2]-1341,U0[:,1]+72+.08/S];spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(U0,F0)as M:ds,_,_,fs,_=M.query(X,threads=3)
with nd.Mesh(U,UF)as M:da,_,_,fa,_=M.query(A,threads=3);db,_,_,fb,_=M.query(B,threads=3)
r=np.maximum(-ds,0);a=np.maximum(-da,0)-r;b=np.maximum(-db,0)-r
out=dict(scope=__doc__,base=base,candidate=tag,points=len(a),uncertain=int(((fs!=0)|(fa!=0)|(fb!=0)).sum()),badAbove0p01=[int((x>.01).sum())for x in (a,b)],badAbove0p05=[int((x>.05).sum())for x in (a,b)],maxExtraMm=[float(x.max())for x in (a,b)],positiveExtraSum=[float(np.maximum(x,0).sum())for x in (a,b)],improved=int((b<a-1e-6).sum()),worsened=int((b>np.maximum(a,.005)+1e-6).sum()),worsenedWitnesses=[dict(sourceMm=X[i].tolist(),baselineExtra=float(a[i]),currentExtra=float(b[i])) for i in np.flatnonzero(b>np.maximum(a,.005)+1e-6)],releaseReady=False)
(G/(tag+'-middle-depth-witness0100.json')).write_text(json.dumps(out,indent=2));print(out)
