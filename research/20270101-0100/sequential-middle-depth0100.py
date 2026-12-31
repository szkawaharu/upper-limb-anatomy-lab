"""Check depth changes of unchanged middle H2 when upper H3 moves.
Use same source vertex/edge/centroid sample points and original upper reserve."""
from pathlib import Path
import json,gzip,numpy as np,sys,hashlib,importlib.util
D=Path('../grid1400');G=Path('../grid0100');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];mid='middle-trap-localh2-depth-edges0100';up0='upper-contact-h3-base0100'
def rd(P,fn,t,h):b=(P/fn).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def get(t,prefix):
 P=D/(t+'-part');q=json.load(open(P/'receipt.json'));return rd(P,prefix+'-source-mm.bin','<f8',q['sourceMmSHA']),rd(P,prefix+'-decoded.bin','<f8',q['decodedSHA'])/S,rd(P,prefix+'-faces.bin','<u4',q['facesSHA']),q
X,Y,F,q=get(mid,'middle');U0,A,AF,ra=get(up0,'trap');U1,B,BF,rb=get(tag,'trap');assert np.array_equal(U0,U1) and np.array_equal(AF,BF)
P=D/(up0+'-part');U=rd(P,'trap-source-original.bin','<f8',ra['sourceSHA']);UF=rd(P,'trap-source-faces.bin','<u4',ra['sourceFacesSHA'])
u=next(x for x in json.load(open(G/'actual-neighbors0100.json'))['neighbors']if x['muscle']=='v59TrapUpper');a=json.load(gzip.open(G/(mid+'-actual-audit')/(u['id']+'-ledger.json.gz')));pts=np.unique(F[np.unique([x['childA']for x in a['witnesses']])]);bounds=(Y[pts].min(0)-3,Y[pts].max(0)+3);sel=np.flatnonzero(((Y[F].min(1)<=bounds[1])&(Y[F].max(1)>=bounds[0])).all(1));ids=np.unique(F[sel]);edges=np.unique(np.sort(F[sel][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def sample(v):return np.vstack([v[ids],v[F[sel]].mean(1),v[edges].mean(1)])
X=sample(X);Y=sample(Y);spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(U,UF)as M:ds,_,_,fs,_=M.query(X,threads=3)
with nd.Mesh(A,AF)as M:da,_,_,fa,_=M.query(Y,threads=3)
with nd.Mesh(B,BF)as M:db,_,_,fb,_=M.query(Y,threads=3)
r=np.maximum(-ds,0);a=np.maximum(-da,0)-r;b=np.maximum(-db,0)-r
out=dict(scope=__doc__,candidate=tag,points=len(a),uncertain=int(((fs!=0)|(fa!=0)|(fb!=0)).sum()),badAbove0p01=[int((x>.01).sum())for x in (a,b)],badAbove0p05=[int((x>.05).sum())for x in (a,b)],positiveExtraSum=[float(np.maximum(x,0).sum())for x in (a,b)],maxExtraMm=[float(x.max())for x in (a,b)],improved=int((b<a-1e-6).sum()),worsened=int((b>np.maximum(a,.005)+1e-6).sum()),releaseReady=False)
(G/(tag+'-reciprocal-middle-depth0100.json')).write_text(json.dumps(out,indent=2)); print(out)
