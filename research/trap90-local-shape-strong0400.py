"""Repair discrete surface chord shape failures of explicitly derived
source-local translation and divergence-free flow trial. Same native source,
all prior fixed pins kept, no release or material-flow certification of
post-repair mesh."""
from pathlib import Path
import numpy as np,json
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix
R=Path('research')
s=(R/'trap90-source-rigidpatch0400.py').read_text();exec(compile(s[:s.index("out={'scope'")],'rigidpatch helper','exec'))
Ztranslation=candidate(12.,10.,.5,'translation');transInfo=metric(Ztranslation)
# Recover deterministic source-local divergence-free fitting helper, not its loop.
s=(R/'trap90-source-divfree0400.py').read_text();exec(compile(s[:s.index("out={'scope'")],'divfree helper','exec'))
sel=select(4.);cen=P[sel];rad=np.minimum(pd[sel]*.9,12.);B=np.concatenate([kernel(P,c,r)for c,r in zip(cen,rad)],axis=2).reshape(3*len(P),-1)
pen=np.repeat(1/rad**2,3);u=np.linalg.solve(B.T@B+np.diag(.05*pen),B.T@target.ravel()).reshape(-1,3);active=np.flatnonzero(np.min(N(Y[:,None]-cen[None])-rad[None],axis=1)<.01)
Zflow=Y.copy();Zflow[active]=integrate(Y[active],cen,rad,u,.75,12);Zflow=(Zflow*S).astype('<f4').astype(float)/S;assert np.array_equal(Zflow[C],Y0[C]);flowInfo=metric(Zflow)
ZflowFull=Y.copy();ZflowFull[active]=integrate(Y[active],cen,rad,u,1.,12);ZflowFull=(ZflowFull*S).astype('<f4').astype(float)/S;assert np.array_equal(ZflowFull[C],Y0[C]);flowFullInfo=metric(ZflowFull)
# Original edge/face source metrics and local free repair. Keep bulk correction's
# target action, repair only one to three topological rings around violations.
L0=L;adj=[set()for _ in range(len(X))]
for i,j in E:adj[i].add(j);adj[j].add(i)
def repair(z0,label):
 e=N(z0[E[:,1]]-z0[E[:,0]])/L0;a=N(np.cross(z0[F[:,1]]-z0[F[:,0]],z0[F[:,2]]-z0[F[:,0]]))/A0
 badE=np.flatnonzero((e<.5)|(e>2));badA=np.flatnonzero((a<.5)|(a>2));core=set(E[badE].ravel().tolist()+F[badA].ravel().tolist());ids=set(core)
 for _ in range(3):ids|=set(v for a in ids for v in adj[a])
 ix=np.array(sorted(v for v in ids if not C[v]),int);mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];L1=L0[ei];A=A0[fi];dim=3*len(ix)
 def data(d):
  p=z0.copy();p[ix]+=d.reshape(-1,3);v=p[ee[:,1]]-p[ee[:,0]];lenv=N(v);er=lenv/L1;aa,bb,cc=p[ff].transpose(1,0,2);p1=bb-aa;p2=cc-aa;cr=np.cross(p1,p2);area=N(cr);ar=area/A;return p,v,lenv,er,p1,p2,cr,area,ar
 def residual(d):
  _,v,lenv,er,p1,p2,cr,area,ar=data(d)
  return np.r_[np.minimum(er-.5015,0)+np.maximum(er-1.9985,0),np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0),d*.0005]
 def jac(d):
  _,v,lenv,er,p1,p2,cr,area,ar=data(d);z=v/np.maximum(lenv[:,None],1e-30)/L1[:,None];z*=((er<.5015)|(er>1.9985))[:,None]
  n=cr/np.maximum(area[:,None],1e-30);gb=np.cross(p2,n)/A[:,None];gc=np.cross(n,p1)/A[:,None];ga=-gb-gc;ws=((ar<.5015)|(ar>1.9985))[:,None];g=[ga*ws,gb*ws,gc*ws];rows=[];cols=[];vals=[]
  def app(ids,gr,off):
   ok=mv[ids]>=0
   for j in range(3):rows.extend((off+np.flatnonzero(ok)).tolist());cols.extend((mv[ids[ok]]*3+j).tolist());vals.extend(gr[ok,j].tolist())
  app(ee[:,0],-z,0);app(ee[:,1],z,0)
  for j in range(3):app(ff[:,j],g[j],len(ee))
  off=len(ee)+len(ff);rows.extend(range(off,off+dim));cols.extend(range(dim));vals.extend([.0005]*dim);return csr_matrix((vals,(rows,cols)),shape=(off+dim,dim))
 before=metric(z0);start=np.zeros(dim);rows=[]
 for lim in [.15,.35]:
  opt=least_squares(residual,np.clip(start,-lim,lim),jac=jac,bounds=(-lim,lim),max_nfev=160,ftol=1e-10,gtol=1e-10,xtol=1e-10);z=(data(opt.x)[0]*S).astype('<f4').astype(float)/S;assert np.array_equal(z[C],Y0[C]);m=metric(z);rt=float(np.median(N(np.einsum('ij,ijk->ik',bary,z[tri])-T)));ix2=np.flatnonzero((z!=Y0).any(1));p=O/f'{label}-repaired-{lim:.2f}-0400.npz';np.savez_compressed(p,index=ix2.astype('<u4'),position=(z[ix2]*S).astype('<f4'))
  row={'limitMm':lim,'metrics':m,'maxLocalRepairMm':float(N(z-z0).max()),'maxTotalTargetMoveMm':float(N(z-Y).max()),'changedTotal':len(ix2),'targetMedianMm':rt,'nfev':opt.nfev,'file':p.name,'deltaSHA':H(p.read_bytes())};rows.append(row);print(label,row,flush=True);start=opt.x
  if m['edgeBad']==m['areaBad']==0:break
 return {'label':label,'before':before,'active':len(ix),'trials':rows}
out={'scope':__doc__,'flow075Before':flowInfo,'flow100Before':flowFullInfo,'trials':[],'releaseReady':False}
for z,label in [(Zflow,'divfree075'),(ZflowFull,'divfree100')]:
 out['trials'].append(repair(z,label));(O/'local-shape-strong0400.json').write_text(json.dumps(out,indent=2))
