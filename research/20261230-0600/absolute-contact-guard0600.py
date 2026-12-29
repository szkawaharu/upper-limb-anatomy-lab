"""Local shape + positive separation repair for absolute candidate's
two newly intersecting surface neighborhoods. Same original pins/90
endpoint. Native-knot diagnostic only; independent contact and shape
interval proofs needed before any adoption."""
import sys,numpy as np,json,hashlib
from pathlib import Path
from scipy.optimize import least_squares,linprog
from scipy.sparse import csr_matrix
sys.path.insert(0,str(Path('research').resolve()))
from direct_sat_contact_v077 import candidate_axes,projection_gap
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
D=Path('../../work0600/stage/research/20261230-0600');p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');r=np.load('/tmp/ramp0530.npz');qpath=D/'ramp87-90-absolute-time2-0600.npz';q=np.load(qpath);assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='05e7f7d30e8187a421a293015f9c4af61557bfff7cf6b93d8691e4fcd5b7a8b7'
F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];X=p['rest'];B=p['nodesWorldFloat32'];Y=B.copy();Y[:,r['index']]=r['position'];Z=B.copy();Z[:,q['index']]=q['position'];assert np.array_equal(Y[-1],Z[-1])and np.array_equal(Y[:,C!=0],Z[:,C!=0])
nb=json.load(open(D/'delta2-nonadjacent-all0530.json'));ns=json.load(open(D/'delta2-nonadjacent-interval0530.json'));ss=json.load(open(D/'delta2-shared-interval0530.json'))
ps={tuple(a)for row in nb['rows']for a in row['newPairs']}|{tuple(a)for row in ns['rows']for a in row['unresolvedPairs']}|{tuple(a)for row in ss['rows']for a in row['unresolvedPairs']}
ps=sorted(ps);assert len(ps)>=20;edgeSkipped=[p for p in ps if len(set(F[p[0]])&set(F[p[1]]))==2];ps=[p for p in ps if p not in edgeSkipped]
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
core=np.unique(F[np.array(ps)].ravel());seed=core.copy()
for j in range(3):seed=np.unique(np.r_[seed,E[np.isin(E,seed).any(1)].ravel()])
ix=seed[C[seed]==0];mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];LL=L[ei];AR=AA[fi];nd=3*len(ix)
print('guards',len(ps),'edgeSkipped',edgeSkipped,'support',len(ix),'edges',len(ee),'faces',len(ff),flush=True)
out={'scope':__doc__,'beforeSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'pairs':ps,'skippedSharedEdge':edgeSkipped,'support':ix.tolist(),'rows':[],'releaseReady':False};o=D/'absolute-contact-guard0600.json'
prev=np.zeros(nd);orig=Z.copy();R0=np.full(len(ee),.502);R1=np.full(len(ee),1.998);T0=np.full(len(ff),.502);T1=np.full(len(ff),1.998)
for k,ang in enumerate(A):
 base=Z[k].astype(float)/S;ref=Y[k].astype(float)/S;guards=[];gm0=[]
 for i,j in ps:
  fa,fb=F[i],F[j];com=set(fa)&set(fb)
  if not com:
   axes=candidate_axes(ref[fa],ref[fb]);n=max(axes,key=lambda n:projection_gap(ref[fa],ref[fb],n));gap=projection_gap(ref[fa],ref[fb],n);assert gap>0,(ang,i,j,gap)
   gm=min(.004,gap*.5);guards.extend((int(a),int(b),n,gm)for a in fa for b in fb)
  else:
   pp=next(iter(com));a=np.setdiff1d(fa,[pp]);b=np.setdiff1d(fb,[pp]);av=ref[a]-ref[pp];bv=ref[b]-ref[pp];mat=np.c_[np.vstack([av,-bv]),np.ones(4)];lp=linprog([0,0,0,-1],A_ub=mat,b_ub=np.zeros(4),bounds=[(-1,1)]*3+[(None,None)],method='highs');assert lp.success
   n=lp.x[:3]/N(lp.x[:3]);gap=float(lp.x[3]/N(lp.x[:3]));assert gap>0,(ang,i,j,gap);gm=min(.004,gap*.5);guards.extend((int(v),int(pp),n,gm)for v in a);guards.extend((int(pp),int(v),n,gm)for v in b)
  gm0.append(gap)
 gi=np.array([a for a,b,n,g in guards]);gj=np.array([b for a,b,n,g in guards]);gn=np.array([n for a,b,n,g in guards]);gm=np.array([g for a,b,n,g in guards]);W=40.
 def data(d):
  v=base.copy();v[ix]+=d.reshape(-1,3);w=v[ee[:,1]]-v[ee[:,0]];ln=N(w);er=ln/LL;aa,bb,cc=v[ff].transpose(1,0,2);ab=bb-aa;ac=cc-aa;cr=np.cross(ab,ac);ar=N(cr)/AR
  return v,w,ln,er,ab,ac,cr,ar
 def residual(d):
  v,w,ln,er,ab,ac,cr,ar=data(d);g=np.maximum(np.einsum('ij,ij->i',v[gi]-v[gj],gn)+gm,0)*W
  return np.r_[np.minimum(er-R0,0)+np.maximum(er-R1,0),np.minimum(ar-T0,0)+np.maximum(ar-T1,0),g,d*.0005,(d-prev)*.00015]
 def jac(d):
  v,w,ln,er,ab,ac,cr,ar=data(d);ge=w/np.maximum(ln[:,None],1e-24)/LL[:,None];ge*=((er<R0)|(er>R1))[:,None];n=cr/np.maximum(N(cr)[:,None],1e-24);gb=np.cross(ac,n)/AR[:,None];gc=np.cross(n,ab)/AR[:,None];ga=-gb-gc;mask=((ar<T0)|(ar>T1))[:,None];rs=[];cs=[];vs=[]
  def app(ids,g,off):
   ok=mv[ids]>=0
   for j in range(3):rs.extend((off+np.flatnonzero(ok)).tolist());cs.extend((mv[ids[ok]]*3+j).tolist());vs.extend(g[ok,j].tolist())
  app(ee[:,0],-ge,0);app(ee[:,1],ge,0)
  for j,g in enumerate([ga*mask,gb*mask,gc*mask]):app(ff[:,j],g,len(ee))
  off=len(ee)+len(ff);gmask=np.einsum('ij,ij->i',v[gi]-v[gj],gn)+gm>0;app(gi,gn*gmask[:,None]*W,off);app(gj,-gn*gmask[:,None]*W,off);off+=len(gi)
  rs.extend(range(off,off+2*nd));cs.extend(list(range(nd))*2);vs.extend([.0005]*nd+[.00015]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(off+2*nd,nd))
 if k==len(A)-1:d=np.zeros(nd)
 else:
  # Pick better of previous smooth update or zero. Fixed candidate endpoint.
  ini=prev if np.linalg.norm(residual(prev))<np.linalg.norm(residual(np.zeros(nd)))else np.zeros(nd)
  opt=least_squares(residual,np.clip(ini,-.5,.5),jac=jac,bounds=(-.5,.5),max_nfev=120,ftol=1e-9,gtol=1e-9,xtol=1e-9);d=opt.x
 v,_,_,_,_,_,_,_=data(d);z=(v*S).astype('<f4');# avoid recomputing/rounding any untouched coordinates
 z[~np.isin(np.arange(len(X)),ix)]=orig[k,~np.isin(np.arange(len(X)),ix)];assert np.array_equal(z[C!=0],orig[k,C!=0])
 w=z.astype(float)/S;er=N(w[ee[:,1]]-w[ee[:,0]])/LL;ar=N(np.cross(w[ff[:,1]]-w[ff[:,0]],w[ff[:,2]]-w[ff[:,0]]))/AR;gap=np.einsum('ij,ij->i',w[gj]-w[gi],gn)
 row={'angle':float(ang),'guardMinGapMm':float(gap.min()),'guardMinMarginResidualMm':float((gap-gm).min()),'guardNonpositive':int((gap<=0).sum()),'edgeBad':int(((er<.5)|(er>2)).sum()),'faceBad':int(((ar<.5)|(ar>2)).sum()),'maxDeltaMm':float(N(d.reshape(-1,3)).max()),'minReferenceGapMm':min(gm0)};out['rows'].append(row);Z[k]=z;prev=d
 if k%4==0 or row['edgeBad']or row['faceBad']or row['guardNonpositive']:print(row,flush=True)
 o.write_text(json.dumps(out,indent=2))
assert np.array_equal(Z[-1],orig[-1]);assert np.array_equal(Z[:,C!=0],orig[:,C!=0]);I=np.unique(np.r_[q['index'],ix]);P=D/'absolute-contact-guard0600.npz';np.savez_compressed(P,index=I,angles=A,position=Z[:,I],sourceSHA=q['sourceSHA'])
out['candidateSHA']=hashlib.file_digest(open(P,'rb'),'sha256').hexdigest();out['summary']={'frames':len(A),'framesWithShapeFailures':sum(bool(r['edgeBad']or r['faceBad'])for r in out['rows']),'framesWithNonpositiveGuards':sum(bool(r['guardNonpositive'])for r in out['rows']),'maximumDeltaMm':max(r['maxDeltaMm']for r in out['rows']),'minimumGuardGapMm':min(r['guardMinGapMm']for r in out['rows'])};o.write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
