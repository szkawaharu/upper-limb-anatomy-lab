"""Matched same-point reciprocal muscle depth across actual measured
broad stock geometry. Compare exact closed lower raw vs its LOD at the
same pose. Stock other surfaces are query points only, never treated
as closed target volumes. No anatomical/release assertion."""
from pathlib import Path
import numpy as np,json,sys,hashlib,importlib.util,time
G=Path('../grid0300');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;ts=time.time();tag=sys.argv[1];angle=int(sys.argv[2]);P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));B=D/(sys.argv[3]+'-part');r=json.load(open(B/'receipt.json'))
def read(p,t,h,d=3):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
X=read(B/'lower-decoded.bin','<f8',r['decodedSHA'])/S;F=read(B/'lower-faces.bin','<u4',r['facesSHA']);Y=read(P/'lower-decoded.bin','<f8',q['decodedSHA'])/S;J=read(P/'lower-faces.bin','<u4',q['facesSHA']);p0=read(B/'lower-parents.bin','<u4',r['parentSHA'],1).ravel();p1=read(P/'lower-parents.bin','<u4',q['parentSHA'],1).ravel();lo=np.minimum(X.min(0),Y.min(0))-.25;hi=np.maximum(X.max(0),Y.max(0))+.25
assert angle==135;ns=json.load(open('../grid0200/lower-actual-neighbors0200.json'));ns['neighbors']=[r for r in ns['neighbors'] if angle in r['angles']];assert len(ns['neighbors'])==16
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
rows=[];rawParents=set();lodParents=set();wits=[]
with nd.Mesh(X,F)as M0,nd.Mesh(Y,J)as M1:
 for n in ns['neighbors']:
  f=n['files'];V=read(f['positions']['path'],f['positions']['dtype'],f['positions']['hash']).astype(float)/S;K=read(f['faces']['path'],'<u4',f['faces']['hash']);ii=np.flatnonzero(((V[K].min(1)<=hi)&(V[K].max(1)>=lo)).all(1));I=np.unique(K[ii]);E=np.unique(np.sort(K[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q=np.vstack([V[I],V[E].mean(1),V[K[ii]].mean(1)]);Q=Q[((Q>=lo)&(Q<=hi)).all(1)];row=dict(neighbor=n['muscle'],points=len(Q),worsened=0,uncertain=0,newlyInside=0,beforeAdverse=0,afterAdverse=0,maxRawMm=0.,maxLodMm=0.,maxWorseningMm=0.)
  if len(Q):
   d0,f0,_,fl0,_=M0.query(Q,threads=4);d1,f1,bc,fl1,_=M1.query(Q,threads=4);x=np.maximum(-d0,0);y=np.maximum(-d1,0);bad=y>np.maximum(x,.005)+1e-6;unc=((fl0!=0)&(abs(d0)>1e-6))|((fl1!=0)&(abs(d1)>1e-6));row.update(worsened=int(bad.sum()),uncertain=int(unc.sum()),newlyInside=int(((y>.005)&(x<=.005)).sum()),beforeAdverse=int((x>.005).sum()),afterAdverse=int((y>.005).sum()),maxRawMm=float(x.max(initial=0)),maxLodMm=float(y.max(initial=0)),maxWorseningMm=float((y-np.maximum(x,.005)).max(initial=0)));rawParents.update(p0[f0[bad|unc]].tolist());lodParents.update(p1[f1[bad|unc]].tolist())
   for i in np.flatnonzero(bad|unc)[:30]:wits.append(dict(neighbor=n['muscle'],pointMm=Q[i].tolist(),before=float(x[i]),after=float(y[i]),lodFace=int(f1[i]),bary=bc[i].tolist()))
  rows.append(row)
  if len(Q):print(row,flush=True)
res=dict(scope=__doc__,tag=tag,angle=angle,rows=rows,totals={k:sum(v[k]for v in rows)for k in ['points','worsened','uncertain','newlyInside','beforeAdverse','afterAdverse']},rawNearestParents=sorted(rawParents),lodNearestParents=sorted(lodParents),witnesses=wits,releaseReady=False,seconds=time.time()-ts);(G/(tag+'-recip-muscles0300.json')).write_text(json.dumps(res,indent=2));print(res['totals'])
