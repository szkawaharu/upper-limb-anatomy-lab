"""Reconstruct the identical fixed middle vertex/edge/centroid sample
set used in the 01:00 reciprocal rejection, plus local wider samples
when requested. Record exact geometry identities and native closest
upper-triangle witnesses. Numerical signed distances, not clinical proof."""
from pathlib import Path
import json,gzip,numpy as np,sys,hashlib,importlib.util,time
D=Path('../grid1400');G=Path('../grid0100');O=Path('../grid0130');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
mid='middle-trap-localh2-depth-edges0100';up='upper-contact-h3-base0100';prev='upper-contact-h3-sequential0100'
def rd(P,fn,t,h):
 b=(P/fn).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def get(t,prefix):
 P=D/(t+'-part');q=json.load(open(P/'receipt.json'));return rd(P,prefix+'-source-mm.bin','<f8',q['sourceMmSHA']),rd(P,prefix+'-decoded.bin','<f8',q['decodedSHA'])/S,rd(P,prefix+'-faces.bin','<u4',q['facesSHA']),q
X,Y,F,midMeta=get(mid,'middle');U0,A,AF,upMeta=get(up,'trap');U1,B,BF,prevMeta=get(prev,'trap');assert np.array_equal(U0,U1)and np.array_equal(AF,BF)
P=D/(up+'-part');U=rd(P,'trap-source-original.bin','<f8',upMeta['sourceSHA']);UF=rd(P,'trap-source-faces.bin','<u4',upMeta['sourceFacesSHA'])
u=next(x for x in json.load(open(G/'actual-neighbors0100.json'))['neighbors']if x['muscle']=='v59TrapUpper');a=json.load(gzip.open(G/(mid+'-actual-audit')/(u['id']+'-ledger.json.gz')));pts=np.unique(F[np.unique([x['childA']for x in a['witnesses']])]);pad=float(sys.argv[1])if len(sys.argv)>1 else 3.
bounds=(Y[pts].min(0)-pad,Y[pts].max(0)+pad);sel=np.flatnonzero(((Y[F].min(1)<=bounds[1])&(Y[F].max(1)>=bounds[0])).all(1));ids=np.unique(F[sel]);edges=np.unique(np.sort(F[sel][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def sample(v):return np.vstack([v[ids],v[F[sel]].mean(1),v[edges].mean(1)])
X=sample(X);Y=sample(Y);spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(U,UF)as M:ds,_,_,fs,_=M.query(X,threads=4)
with nd.Mesh(A,AF)as M:da,fi,bc,fa,_=M.query(Y,threads=4)
with nd.Mesh(B,BF)as M:db,_,_,fb,_=M.query(Y,threads=4)
reserve=np.maximum(-ds,0);a=np.maximum(-da,0)-reserve;b=np.maximum(-db,0)-reserve;bad=b>np.maximum(a,.005)+1e-6
err=np.abs(np.linalg.norm(Y-np.einsum('ij,ijk->ik',bc,A[AF[fi]]),axis=1)-np.abs(da));assert err.max(initial=0)<1e-8
if pad==3.:assert len(X)==169251 and int(bad.sum())==8509
out=dict(scope=__doc__,pad=pad,mid=mid,upper=up,priorRejected=prev,points=len(Y),vertexSamples=len(ids),centroidSamples=len(sel),edgeSamples=len(edges),boundsMm=[bounds[0].tolist(),bounds[1].tolist()],uncertain=int(((fs!=0)|(fa!=0)|(fb!=0)).sum()),badAbove0p01=[int((x>.01).sum())for x in (a,b)],badAbove0p05=[int((x>.05).sum())for x in (a,b)],positiveExtraSum=[float(np.maximum(x,0).sum())for x in (a,b)],worsened=int(bad.sum()),witnessResidualMm=float(err.max(initial=0)),sourceSampleSHA=H(X.tobytes()),posedSampleSHA=H(Y.tobytes()),upperBaseSHA=upMeta['decodedSHA'],upperFaceSHA=upMeta['facesSHA'],midSHA=midMeta['decodedSHA'],releaseReady=False,seconds=time.time()-ts)
name=f'reciprocal-middle-samples-pad{pad:g}';np.savez_compressed(O/(name+'.npz'),X=X,Q=Y,reserve=reserve,d0=da,face=fi,bary=bc,flag=fa,sourceFlag=fs,rejectedDepth=db);(O/(name+'.json')).write_text(json.dumps(out,indent=2));print(out,flush=True)
