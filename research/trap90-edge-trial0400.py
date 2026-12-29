"""Independent 90° upper trapezius source shape diagnostic and local edge-band
correction. Exact old pins preserved; no claim of continuous or visual pass."""
from pathlib import Path
s=Path('research/four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
from scipy.optimize import least_squares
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
active=set(core)
for _ in range(3):active|=set(v for a in active for v in adj[a])
ix=np.asarray(sorted(v for v in active if not C[v]),int);mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];L=L0[ei];A=A0[fi];dim=3*len(ix)
def data(d):
 p=Y.copy();p[ix]+=d.reshape(-1,3);v=p[ee[:,1]]-p[ee[:,0]];u=N(v);er=u/L;aa,bb,cc=p[ff].transpose(1,0,2);p1=bb-aa;p2=cc-aa;cr=np.cross(p1,p2);a=N(cr);ar=a/A;return p,v,u,er,p1,p2,cr,a,ar
def res(d):
 _,v,u,er,p1,p2,cr,a,ar=data(d)
 return np.r_[np.minimum(er-.5015,0)+np.maximum(er-1.9985,0),np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0),d*.0005]
def jac(d):
 _,v,u,er,p1,p2,cr,a,ar=data(d);z=v/np.maximum(u[:,None],1e-30)/L[:,None];z*=((er<.5015)|(er>1.9985))[:,None]
 n=cr/np.maximum(a[:,None],1e-30);gb=np.cross(p2,n)/A[:,None];gc=np.cross(n,p1)/A[:,None];ga=-gb-gc;ws=((ar<.5015)|(ar>1.9985))[:,None];g=[ga*ws,gb*ws,gc*ws];rows=[];cols=[];vals=[]
 def app(ids,gr,off):
  ok=mv[ids]>=0
  for j in range(3):rows.extend((off+np.flatnonzero(ok)).tolist());cols.extend((mv[ids[ok]]*3+j).tolist());vals.extend(gr[ok,j].tolist())
 app(ee[:,0],-z,0);app(ee[:,1],z,0)
 for j in range(3):app(ff[:,j],g[j],len(ee))
 off=len(ee)+len(ff);rows.extend(range(off,off+dim));cols.extend(range(dim));vals.extend([.0005]*dim);return csr_matrix((vals,(rows,cols)),shape=(off+dim,dim))
out={'scope':__doc__,'baseline':baseline,'active':len(ix),'originalFixed':int(C.sum()),'candidates':[],'releaseReady':False}
start=np.zeros(dim)
for lim in [.35,.75]:
 opt=least_squares(res,np.clip(start,-lim,lim),jac=jac,bounds=(-lim,lim),max_nfev=180,ftol=1e-10,gtol=1e-10,xtol=1e-10)
 z=(data(opt.x)[0]*S).astype('<f4').astype(float)/S;assert np.array_equal(z[C],Y[C]);i=np.flatnonzero((z!=Y).any(1));file=O/f'trap-edge-{lim:.2f}-0400.npz';np.savez_compressed(file,index=i.astype('<u4'),position=(z[i]*S).astype('<f4'))
 r={'boundPerAxisMm':lim,'changed':len(i),'maxMoveMm':float(N(z-Y).max()),'nfev':opt.nfev,'optSuccess':bool(opt.success),'cost':float(opt.cost),'metrics':metric(z),'deltaSHA':H(file.read_bytes())}
 out['candidates'].append(r);print(json.dumps(r),flush=True);(O/'trap-edge0400.json').write_text(json.dumps(out,indent=2));start=opt.x
 if r['metrics']['edgeBad']==r['metrics']['areaBad']==0:break
