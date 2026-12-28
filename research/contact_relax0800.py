"""Refine research-only source minor contact candidate using SAT-certified local separating planes.
Preserve exact pins and trust region; do not call prior rejected trial accepted. Independently check exact contact and volume."""
from pathlib import Path as P
import numpy as np, json, hashlib, time
from scipy.spatial import cKDTree
from scipy.optimize import minimize
D0=P('recovery1229-0730');O=P('recovery1229-0800')
src=(D0/'neo_dual0730.py').read_text();exec(compile(src[:src.index('mu=1.')],'exact dual source material setup','exec'))
# D, W etc from source setup; output O set again.
O=P('recovery1229-0800');pref=O/'solver';report=json.load(open(pref/'receipt.json'))
a=np.load(pref/'minor-post-contact-0-nodes.npz');assert hashlib.sha256((pref/'minor-post-contact-0-nodes.npz').read_bytes()).hexdigest()==report['nodesSHA'];X0=a['nodesMm'];assert np.array_equal(a['elements'],E)
C0=np.fromfile(pref/'minor-post-contact-0.f32','<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(X0[:len(V)],C0) and np.array_equal(C0[pin],target[pin])
source=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(source[:source.index("D=P('recovery1229-0700')")],'exact prior pair helper','exec'))
S=P('recovery1229-0430/p53');rr=json.load(open(S/'receipt.json'));row=next(x for x in next(f for f in rr['source']if f['elev']==0)['rows']if x['id']=='v60DeltPost');raw=(S/row['positions']['file']).read_bytes();ff=(S/row['faces']['file']).read_bytes();assert H(raw)==row['positions']['sha'] and H(ff)==row['faces']['sha']
B=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;BF=np.frombuffer(ff,'<u4').reshape(-1,3).astype(int)
h,u,_=enumerate_pairs(C0[F],B[BF]);assert not h and not u
# Every pair which could overlap after per-coordinate trust displacement must be covered.
trust=.45;Ta=C0[F];Tb=B[BF];ac=Ta.mean(1);ar=norm(Ta-ac[:,None]).max(1);bc=Tb.mean(1);br=norm(Tb-bc[:,None]).max(1);tree=cKDTree(bc);ids=[];ns=[];bs=[];unc=[]
for st in range(0,len(Ta),500):
 ls=tree.query_ball_point(ac[st:st+500],ar[st:st+500]+br.max()+trust*np.sqrt(3)+1e-6);ii=np.repeat(np.arange(st,st+len(ls)),[len(x)for x in ls]);jj=np.concatenate([np.asarray(x,int)for x in ls]);ok=norm(ac[ii]-bc[jj])<=ar[ii]+br[jj]+trust*np.sqrt(3)+1e-6
 ii=ii[ok];jj=jj[ok];A=Ta[ii];BB=Tb[jj];ok=((A.min(1)-trust<=BB.max(1)+1e-7)&(BB.min(1)<=A.max(1)+trust+1e-7)).all(1);ii=ii[ok];jj=jj[ok];A=A[ok];BB=BB[ok]
 d,n=sat(A,BB);good=d>1e-7
 unc.extend(list(zip(ii[~good].tolist(),jj[~good].tolist())))
 if not good.any():continue
 ii=ii[good];n=n[good];BB=BB[good];d=d[good]
 # Use only one separating axis for each pair. A small positive margin relative to current gap.
 t=np.einsum('nvi,ni->nv',BB,n).max(1)+np.minimum(.0001,d*.25)
 ids.append(F[ii].ravel());ns.append(np.repeat(n,3,axis=0));bs.append(np.repeat(t,3))
ids=np.concatenate(ids);ns=np.concatenate(ns);bs=np.concatenate(bs)
# Dedupe repeated geometric planes using vertex and normal and support rounding only for duplicate detection (retain most strict).
keep={};keys=np.c_[ids,np.round(ns,8),np.round(bs,7)]
for i,row in enumerate(keys):
 k=tuple(row);prev=keep.get(k)
 if prev is None or bs[i]>bs[prev]:keep[k]=i
k=np.array(list(keep.values()));ids=ids[k];ns=ns[k];bs=bs[k]
gap0=np.einsum('ij,ij->i',X0[ids],ns)-bs;assert gap0.min()>0
print('CERTIFICATE_ROWS',len(ids),'minSlack',gap0.min(),'uncertified',len(unc),flush=True)
cnt=np.bincount(ids,minlength=len(W));cw=weights[ids]/np.maximum(cnt[ids],1)
mu=1.;bulk=100.;floor=.15;soft=.004*weights
pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+bulk*.06)+soft[free]+weights[free]*10,1e-6))
desired=W.copy();desired[:len(V)]=target
def phi(J,bulk):
 c=np.maximum(J,floor);l=np.log(c);p=-mu*l+bulk*.5*l*l;pd=(-mu+bulk*l)/c;pdd=(mu+bulk-bulk*l)/(c*c);lo=J<floor;d=J[lo]-floor;p[lo]+=pd[lo]*d+.5*pdd[lo]*d*d;pd[lo]+=pdd[lo]*d;return p,pd
def bar(z):
 # Smooth C2 extension below positive gap. Final exact certificate backtracking separately.
 f=.003;c=np.maximum(z,f);v=-np.log(c);g=-1/c;gg=1/c**2;lo=z<f;d=z[lo]-f;v[lo]+=g[lo]*d+.5*gg[lo]*d*d;g[lo]+=gg[lo]*d;return v,g
out=[]
for bulk,tau in [(100.,.006),(300.,.008)]:
 def fun(u):
  Y=X0.copy();Y[free]+=u.reshape(-1,3)/pre[:,None];A=deform(Y);J=np.linalg.det(A);p,pd=phi(J,bulk);err=Y-desired;gaps=np.einsum('ij,ij->i',Y[ids],ns)-bs;bv,bg=bar(gaps)
  val=float(np.sum(halfvol*(mu*.5*((A*A).sum((1,2))-3)+p))+.5*np.sum(soft*norm(err)**2)+tau*np.sum(cw*bv))
  co=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);P=mu*A+pd[:,None,None]*co;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P,G)*halfvol[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err;np.add.at(g,ids,tau*cw[:,None]*bg[:,None]*ns);return val,(g[free]/pre[:,None]).ravel()
 lim=np.where(free<len(V),trust,1.2)*pre;bound=np.repeat(lim,3);bounds=list(zip(-bound,bound))
 u=np.zeros(len(free)*3);r=minimize(fun,u,method='L-BFGS-B',jac=True,bounds=bounds,options={'maxiter':300,'ftol':1e-10,'gtol':1e-5,'maxcor':16,'maxls':25})
 Y=X0.copy();Y[free]+=r.x.reshape(-1,3)/pre[:,None]
 dg=np.einsum('ij,ij->i',(Y-X0)[ids],ns);valid=dg<0;step=min(1.,float(np.min(gap0[valid]/-dg[valid])*.98))if valid.any()else 1.
 # Keep every separating certificate after interpolation. Reference the exact source, not a release-accepted pose.
 candidates=[('raw',Y),('certified',X0+step*(Y-X0))]
 for tag,X in candidates:
  Z=(X[:len(V)]*s).astype('<f4');Z[pin]=(target[pin]*s).astype('<f4');X[:len(V)]=Z.astype(float)/s;assert np.array_equal(Z[pin],(target[pin]*s).astype('<f4'))
  gap=np.einsum('ij,ij->i',X[ids],ns)-bs;h,u,_=enumerate_pairs(X[:len(V)][F],B[BF]);row={'tag':tag,'bulk':bulk,'tau':tau,'trustMmPerCoord':trust,'step':step if tag=='certified'else 1.,'converged':bool(r.success),'iterations':int(r.nit),'gradientInf':float(np.max(abs(r.jac))),'metrics':stat(X),'posteriorPairs':len(h),'posteriorUnresolved':len(u),'minCertificateSlack':float(gap.min()),'violatedRows':int((gap<0).sum()),'uncertifiedNearPairs':len(unc),'surfaceSHA':H(Z.tobytes())}
  p=O/f'relax-{bulk}-{tag}.f32';p.write_bytes(Z.tobytes());np.savez_compressed(O/f'relax-{bulk}-{tag}-nodes.npz',nodesMm=X,elements=E)
  out.append(row);print('RELAX',json.dumps(row),flush=True)
  (O/'relax-audit.json').write_text(json.dumps({'scope':'SAT local trust-region barrier, original source fixed, no release','baseline':stat(X0),'rows':out,'releaseReady':False},indent=2))
