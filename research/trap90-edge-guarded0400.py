"""Independent 90° upper trapezius guarded source shape and local edge-band
correction. Exact old pins preserved; no claim of continuous or visual pass."""
from pathlib import Path
s=Path('research/four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
from scipy.optimize import least_squares,linprog
from direct_sat_contact_v077 import candidate_axes,projection_gap
from scipy.sparse import csr_matrix
O=Path('/tmp/shoulder0400');O.mkdir(exist_ok=True)
X,Y,F,C=reg['trap'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
L0=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
def volume(p):
 q=p-p.mean(0);return float(np.einsum('ij,ij->i',q[F[:,0]],np.cross(q[F[:,1]],q[F[:,2]])).sum()/6)
vol0=volume(X)
def metric(z):
 e=N(z[E[:,1]]-z[E[:,0]])/L0;a=N(np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]]))/A0
 return {'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'volumeRatio':volume(z)/vol0}
baseline=metric(Y);assert baseline['edgeBad']==91 and baseline['areaBad']==0
old=N(Y[E[:,1]]-Y[E[:,0]])/L0;bad=np.flatnonzero((old<.5)|(old>2));core=set(E[bad].ravel().tolist());adj=[set()for _ in range(len(X))]
for i,j in E:adj[i].add(j);adj[j].add(i)
# Exact previous separated nonadjacent or vertex-sharing self-pair guard.
audit=json.load(open(O/'trap-edge-0.75-0400-audit.json'));assert audit['summary']['newSelf']==3 and audit['summary']['newShared']==2
guards=[];guardProof=[]
for ii,jj in audit['self']['newPairs']+audit['shared']['newPairs']:
 f0,f1=F[ii],F[jj];common=set(f0)&set(f1);core|=set(f0.tolist()+f1.tolist())
 if not common:
  n=max(candidate_axes(Y[f0],Y[f1]),key=lambda n:projection_gap(Y[f0],Y[f1],n));gap=projection_gap(Y[f0],Y[f1],n);assert gap>0
  margin=min(.003,gap*.5)
  guards.extend((int(i),int(j),n,margin)for i in f0 for j in f1)
 else:
  assert len(common)==1
  p=next(iter(common));a=np.setdiff1d(f0,[p]);b=np.setdiff1d(f1,[p]);A=Y[a]-Y[p];B=Y[b]-Y[p]
  mat=np.c_[np.vstack([A,-B]),np.ones(4)];lp=linprog([0,0,0,-1],A_ub=mat,b_ub=np.zeros(4),bounds=[(-1,1)]*3+[(None,None)],method='highs');assert lp.success
  n=lp.x[:3]/N(lp.x[:3]);gap=float(lp.x[3]/N(lp.x[:3]));assert gap>0;margin=min(.003,gap*.5)
  guards.extend((int(i),int(p),n,margin)for i in a);guards.extend((int(p),int(j),n,margin)for j in b)
 guardProof.append({'faces':[ii,jj],'shared':len(common),'originalGapMm':gap,'chosenMarginMm':margin,'axis':n.tolist()})
gi=np.array([r[0]for r in guards],int);gj=np.array([r[1]for r in guards],int);gn=np.array([r[2]for r in guards]);gm=np.array([r[3]for r in guards])
active=set(core)
for _ in range(3):active|=set(v for a in active for v in adj[a])
ix=np.asarray(sorted(v for v in active if not C[v]),int);mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];L=L0[ei];A=A0[fi];dim=3*len(ix)
def data(d):
 p=Y.copy();p[ix]+=d.reshape(-1,3);v=p[ee[:,1]]-p[ee[:,0]];u=N(v);er=u/L;aa,bb,cc=p[ff].transpose(1,0,2);p1=bb-aa;p2=cc-aa;cr=np.cross(p1,p2);a=N(cr);ar=a/A;return p,v,u,er,p1,p2,cr,a,ar
def res(d):
 p,v,u,er,p1,p2,cr,a,ar=data(d)
 guard=np.maximum(np.einsum('ij,ij->i',p[gi]-p[gj],gn)+gm,0)*20
 return np.r_[np.minimum(er-.5015,0)+np.maximum(er-1.9985,0),np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0),guard,d*.0005]
def jac(d):
 p,v,u,er,p1,p2,cr,a,ar=data(d);z=v/np.maximum(u[:,None],1e-30)/L[:,None];z*=((er<.5015)|(er>1.9985))[:,None]
 n=cr/np.maximum(a[:,None],1e-30);gb=np.cross(p2,n)/A[:,None];gc=np.cross(n,p1)/A[:,None];ga=-gb-gc;ws=((ar<.5015)|(ar>1.9985))[:,None];g=[ga*ws,gb*ws,gc*ws];rows=[];cols=[];vals=[]
 def app(ids,gr,off):
  ok=mv[ids]>=0
  for j in range(3):rows.extend((off+np.flatnonzero(ok)).tolist());cols.extend((mv[ids[ok]]*3+j).tolist());vals.extend(gr[ok,j].tolist())
 app(ee[:,0],-z,0);app(ee[:,1],z,0)
 for j in range(3):app(ff[:,j],g[j],len(ee))
 off=len(ee)+len(ff);gmask=(np.einsum('ij,ij->i',p[gi]-p[gj],gn)+gm)>0;app(gi,gn*gmask[:,None]*20,off);app(gj,-gn*gmask[:,None]*20,off);off+=len(guards);rows.extend(range(off,off+dim));cols.extend(range(dim));vals.extend([.0005]*dim);return csr_matrix((vals,(rows,cols)),shape=(off+dim,dim))
out={'scope':__doc__,'baseline':baseline,'active':len(ix),'originalFixed':int(C.sum()),'guards':guardProof,'candidates':[],'releaseReady':False}
start=np.zeros((len(ix),3));q=np.load(O/'trap-edge-0.75-0400.npz');z=q['position'].astype(float)/S;start[mv[q['index']]]=z-Y[q['index']];start=start.ravel()
for lim in [.75]:
 opt=least_squares(res,np.clip(start,-lim,lim),jac=jac,bounds=(-lim,lim),max_nfev=180,ftol=1e-10,gtol=1e-10,xtol=1e-10)
 z=(data(opt.x)[0]*S).astype('<f4').astype(float)/S;assert np.array_equal(z[C],Y[C]);i=np.flatnonzero((z!=Y).any(1));file=O/f'trap-edge-guarded-{lim:.2f}-0400.npz';np.savez_compressed(file,index=i.astype('<u4'),position=(z[i]*S).astype('<f4'))
 r={'boundPerAxisMm':lim,'changed':len(i),'maxMoveMm':float(N(z-Y).max()),'nfev':opt.nfev,'optSuccess':bool(opt.success),'cost':float(opt.cost),'metrics':metric(z),'guardMinGapMm':float(np.min(np.einsum('ij,ij->i',z[gj]-z[gi],gn))),'deltaSHA':H(file.read_bytes())}
 out['candidates'].append(r);print(json.dumps(r),flush=True);(O/'trap-edge-guarded0400.json').write_text(json.dumps(out,indent=2));start=opt.x
 if r['metrics']['edgeBad']==r['metrics']['areaBad']==0:break
