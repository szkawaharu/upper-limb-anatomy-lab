"""Guard two nonadjacent and four shared-vertex failures of stronger
source-local flow trial with exact original positive separating axes.
Locally repair only the offending neighborhoods, preserving all original
pins and strict source shape metrics. Research-only static endpoint."""
from pathlib import Path
import json,numpy as np
from scipy.optimize import least_squares,linprog
from scipy.sparse import csr_matrix
from direct_sat_contact_v077 import candidate_axes,projection_gap
R=Path('research');s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
O=Path('/tmp/shoulder0400');X,Y0,F,C=reg['trap'];base=np.load(O/'trap-edge-guarded-0.75-0400.npz');Y=Y0.copy();Y[base['index']]=base['position'].astype(float)/S
q=np.load(O/'divfree100-guarded-0.35-0400.npz');Z0=Y0.copy();Z0[q['index']]=q['position'].astype(float)/S;assert np.array_equal(Z0[C],Y0[C])
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L0=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
def vol(p):
 p=p-p.mean(0);return float(np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6)
vol0=vol(X)
def metric(p):
 e=N(p[E[:,1]]-p[E[:,0]])/L0;a=N(np.cross(p[F[:,1]]-p[F[:,0]],p[F[:,2]]-p[F[:,0]]))/A0
 return {'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'volumeRatio':vol(p)/vol0}
a=json.load(open(O/'divfree100-repaired-0.35-0400-audit.json'));b=json.load(open(O/'divfree100-guarded-0.35-0400-audit.json'));assert a['summary']['newSelf']==2 and a['summary']['newShared']==4 and b['self']['newRelativePose']==1 and b['shared']['newBeyondSimplex']==2
guards=[];gp=[];core=set()
for i,j in a['self']['newPairs']+a['shared']['newPairs']+b['self']['newPairs']+b['shared']['newPairs']:
 fa,fb=F[i],F[j];core|=set(fa.tolist()+fb.tolist());common=set(fa)&set(fb)
 if not common:
  n=max(candidate_axes(Y[fa],Y[fb]),key=lambda n:projection_gap(Y[fa],Y[fb],n));gap=projection_gap(Y[fa],Y[fb],n);assert gap>0;gm=min(.003,gap*.5)
  guards.extend((int(a),int(b),n,gm)for a in fa for b in fb)
 else:
  assert len(common)==1;p=next(iter(common));a=np.setdiff1d(fa,[p]);b=np.setdiff1d(fb,[p]);A=Y[a]-Y[p];B=Y[b]-Y[p];mat=np.c_[np.vstack([A,-B]),np.ones(4)];res=linprog([0,0,0,-1],A_ub=mat,b_ub=np.zeros(4),bounds=[(-1,1)]*3+[(None,None)],method='highs');assert res.success;n=res.x[:3]/N(res.x[:3]);gap=float(res.x[3]/N(res.x[:3]));assert gap>0;gm=min(.003,gap*.5)
  guards.extend((int(v),int(p),n,gm)for v in a);guards.extend((int(p),int(v),n,gm)for v in b)
 gp.append({'faces':[i,j],'shared':len(common),'originalGapMm':gap,'margin':gm,'axis':n.tolist()})
gi=np.array([x[0]for x in guards]);gj=np.array([x[1]for x in guards]);gn=np.array([x[2]for x in guards]);gm=np.array([x[3]for x in guards]);adj=[set()for _ in range(len(X))]
for i,j in E:adj[i].add(j);adj[j].add(i)
active=set(core)
for _ in range(3):active|=set(v for a in active for v in adj[a])
ix=np.array(sorted(i for i in active if not C[i]),int);mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];L=L0[ei];A=A0[fi];dim=3*len(ix)
def data(d):
 p=Z0.copy();p[ix]+=d.reshape(-1,3);v=p[ee[:,1]]-p[ee[:,0]];l=N(v);er=l/L;t=p[ff];p1=t[:,1]-t[:,0];p2=t[:,2]-t[:,0];cr=np.cross(p1,p2);ar0=N(cr);ar=ar0/A;return p,v,l,er,p1,p2,cr,ar0,ar
def residual(d):
 p,v,l,er,p1,p2,cr,ar0,ar=data(d);g=np.maximum(np.einsum('ij,ij->i',p[gi]-p[gj],gn)+gm,0)*20
 return np.r_[np.minimum(er-.5015,0)+np.maximum(er-1.9985,0),np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0),g,d*.0005]
def jac(d):
 p,v,l,er,p1,p2,cr,ar0,ar=data(d);z=v/np.maximum(l[:,None],1e-30)/L[:,None];z*=((er<.5015)|(er>1.9985))[:,None];n=cr/np.maximum(ar0[:,None],1e-30);gb=np.cross(p2,n)/A[:,None];gc=np.cross(n,p1)/A[:,None];ga=-gb-gc;ws=((ar<.5015)|(ar>1.9985))[:,None];g=[ga*ws,gb*ws,gc*ws];rows=[];cols=[];vals=[]
 def app(ids,gr,off):
  ok=mv[ids]>=0
  for j in range(3):rows.extend((off+np.flatnonzero(ok)).tolist());cols.extend((mv[ids[ok]]*3+j).tolist());vals.extend(gr[ok,j].tolist())
 app(ee[:,0],-z,0);app(ee[:,1],z,0)
 for j in range(3):app(ff[:,j],g[j],len(ee))
 off=len(ee)+len(ff);gmask=np.einsum('ij,ij->i',p[gi]-p[gj],gn)+gm>0;app(gi,gn*gmask[:,None]*20,off);app(gj,-gn*gmask[:,None]*20,off);off+=len(guards)
 rows.extend(range(off,off+dim));cols.extend(range(dim));vals.extend([.0005]*dim);return csr_matrix((vals,(rows,cols)),shape=(off+dim,dim))
qtar=np.load(O/'source-ray-targets0400.npz');ray=json.load(open(O/'source-ray0400.json'))['rows'];j=np.array([i for i,k in enumerate(qtar['row'])if ray[k]['bone']=='clavicle' and ray[k]['neutralFirstCrossMm']<=20]);tri=qtar['tri'][j];bary=qtar['bary'][j];T=qtar['target'][j]
out={'scope':__doc__,'before':metric(Z0),'guards':gp,'active':len(ix),'rows':[],'releaseReady':False}
start=np.zeros(dim)
for lim in [.15,.35]:
 opt=least_squares(residual,np.clip(start,-lim,lim),jac=jac,bounds=(-lim,lim),max_nfev=180,ftol=1e-10,gtol=1e-10,xtol=1e-10)
 z=(data(opt.x)[0]*S).astype('<f4').astype(float)/S;assert np.array_equal(z[C],Y0[C]);m=metric(z);gap=float((np.einsum('ij,ij->i',z[gj]-z[gi],gn)-gm).min());where=np.flatnonzero((z!=Y0).any(1));file=O/f'divfree100-cumulative-{lim:.2f}-0400.npz';np.savez_compressed(file,index=where.astype('<u4'),position=(z[where]*S).astype('<f4'))
 r={'limitMm':lim,'metrics':m,'minGuardResidualMm':gap,'localMoveMm':float(N(z-Z0).max()),'targetMedianMm':float(np.median(N(np.einsum('ij,ijk->ik',bary,z[tri])-T))),'file':file.name,'deltaSHA':H(file.read_bytes())};out['rows'].append(r);print(r,flush=True);(O/'strong-guard-cumulative0400.json').write_text(json.dumps(out,indent=2));start=opt.x
 if m['edgeBad']==m['areaBad']==0 and gap>=-1e-6:break
