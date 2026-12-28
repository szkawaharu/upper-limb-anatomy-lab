"""Source exact static numerical relaxation segment guard for all actual GPU parts and separate source peers.
Only preserve separation for pairs not intersecting at the starting trial. No release or physical motion claim."""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
D=P('recovery1229-0730');O=P('recovery1229-0800')
# original and actual body reference plus prior contact baseline exact arrays
src=(O/'contact_relax_independent0800.py').read_text()
# skip contact bone sampling setup, execute only data loader and all-neighbor loop
start=src[:src.index('helper=')]
exec(compile(start,'verified source/actual body loader','exec'))
part=src[src.index("src=P('recovery1229-0700"):src.index('oldPairs=')]
exec(compile(part,'exact all neighbors','exec'))
A0=Y;tar=np.fromfile(O/'relax-100.0-raw.f32','<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(A0[pin],tar[pin])
trust=float(np.max(abs(tar-A0)));A=A0[F];A1=tar[F];ac=A.mean(1);ar=norm(A-ac[:,None]).max(1)
rows=[];limits=[]
for n,(V,G) in B.items():
 if not (((A0.min(0)-trust<=V.max(0))&(V.min(0)<=A0.max(0)+trust)).all()):continue
 B0=V[G];bc=B0.mean(1);br=norm(B0-bc[:,None]).max(1);tree=cKDTree(bc);limit=1.;cert=0;existing=0;unc=0;limiting=None
 for st in range(0,len(A),500):
  ls=tree.query_ball_point(ac[st:st+500],ar[st:st+500]+br.max()+trust*np.sqrt(3)+1e-7)
  ii=np.repeat(np.arange(st,st+len(ls)),[len(q)for q in ls]);jj=np.concatenate([np.asarray(x,int)for x in ls]);ok=norm(ac[ii]-bc[jj])<=ar[ii]+br[jj]+trust*np.sqrt(3)+1e-7
  ii=ii[ok];jj=jj[ok];AA=A[ii];BB=B0[jj];ok=((AA.min(1)-trust<=BB.max(1)+1e-7)&(BB.min(1)<=AA.max(1)+trust+1e-7)).all(1)
  ii=ii[ok];jj=jj[ok];AA=AA[ok];BB=BB[ok]
  if not len(ii):continue
  g,nv=sat(AA,BB);near=g<=1e-7
  for x,y,ta,tb in zip(ii[near],jj[near],AA[near],BB[near]):
   if tri(*ta.tolist(),*tb.tolist()):existing+=1
   else:unc+=1
  sep=~near
  if not sep.any():continue
  ii=ii[sep];jj=jj[sep];BB=BB[sep];nv=nv[sep];g=g[sep];g1=np.einsum('nvi,ni->nv',A1[ii],nv).min(1)-np.einsum('nvi,ni->nv',BB,nv).max(1)
  cert+=len(g);bad=g1<1e-7
  if bad.any():
   alpha=(g[bad]-1e-7)/np.maximum(g[bad]-g1[bad],1e-20);k=np.argmin(alpha);ix=np.flatnonzero(bad)[k]
   if alpha[k]<limit:limit=float(alpha[k]);limiting={'F':int(ii[ix]),'neighborF':int(jj[ix]),'gapStart':float(g[ix]),'gapEnd':float(g1[ix])}
 row={'neighbor':n,'certifiedNearPairs':cert,'existingIntersectionPairs':existing,'uncertainNearPairs':unc,'safeLimit':limit,'limiting':limiting};rows.append(row);limits.append(limit);print('GUARD',json.dumps(row),flush=True)
alpha=max(0.,min(1.,min(limits)*.95))
U=A0+alpha*(tar-A0);Z0=(U*s).astype('<f4');Z0[pin]=(A0[pin]*s).astype('<f4');U=Z0.astype(float)/s
out=[]
for n,(V,G)in B.items():
 if not (((A0.min(0)-trust<=V.max(0))&(V.min(0)<=A0.max(0)+trust)).all()):continue
 h0,u0,_=enumerate_pairs(A0[F],V[G]);h1,u1,_=enumerate_pairs(U[F],V[G]);q=details((h0,u0,0),(h1,u1,0));q['name']=n
 if q['baseIntersections'] or q['candidateIntersections'] or q['newUnresolved']:out.append(q)
print('FINAL_GUARD',alpha,'newActual',sum(x['newIntersections']for x in out if not x['name'].startswith('source-')),'newHypothetical',sum(x['newIntersections']for x in out if x['name'].startswith('source-')),'newUnresolved',sum(x['newUnresolved']for x in out),flush=True)
f=O/'relax-100-fullguard.f32';f.write_bytes(Z0.tobytes())
(O/'fullguard-proof.json').write_text(json.dumps({'scope':__doc__,'trustMmPerCoordinate':trust,'alpha':alpha,'surfaceSHA':H(f.read_bytes()),'guardRows':rows,'checks':out,'releaseReady':False},indent=2))
