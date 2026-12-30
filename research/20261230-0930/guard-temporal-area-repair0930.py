"""Fit a zero-at-87° smooth polynomial free-node correction over the
33 archived 86–87° bone knots. Eliminate newly introduced material
direction/edge/area diagnostics relative to the old transported field;
never waive its pre-existing failures. Fixed source owners/seams exact."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import csr_matrix
from scipy.optimize import least_squares
P0=Path('../../work0930/results/guard-transport0930.py')
s=P0.read_text();exec(s[:s.index('manifest=json.load')])
OUT=Path('../../work0930/results');manifest=json.load(open('../results/lat-lower-native0630.json'))
angles=np.array([86+i/32 for i in range(33)])
# Only triangles whose vertices actually change between guarded and prior
# static fields; source transportation is pointwise linear in correction.
active0=np.ones(len(raw),bool);F0=Ffull
E0=np.unique(np.sort(F0[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Eall=np.unique(np.sort(Ffull[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
Q0,ar0=basis(rest,F0);le0=N(rest[E0[:,1]]-rest[E0[:,0]])
ys=[];bases=[];seed=set();rows=[]
for ang in angles:
 rr=next(r for r in manifest['rows']if r['angle']==ang);buf=(Path('/tmp/native-lat-lower0630')/rr['file']).read_bytes();assert H(buf)==rr['sha'];Ln=np.frombuffer(buf,'<f4').reshape(-1,3)
 a=np.fromfile(OUT/'temporal-knots'/f'base-{ang:g}.f32','<f4').reshape(-1,3).astype(float)/S;b=np.fromfile(OUT/'temporal-knots'/f'candidate-{ang:g}.f32','<f4').reshape(-1,3).astype(float)/S;bases.append(a);ys.append(b)
 sv0=np.linalg.svd(jgrad(a,F0,Q0),compute_uv=False);sv1=np.linalg.svd(jgrad(b,F0,Q0),compute_uv=False);er0=N(a[E0[:,1]]-a[E0[:,0]])/le0;er1=N(b[E0[:,1]]-b[E0[:,0]])/le0;ar0m=sv0[:,0]*sv0[:,1];ar1m=sv1[:,0]*sv1[:,1];bad=lambda v:(v<.5)|(v>2);badD=lambda v:(v[:,0]>2)|(v[:,1]<.5)
 nf=(badD(sv1)&~badD(sv0))|bad(ar1m);ne=bad(er1);seed.update(F0[nf].ravel());seed.update(E0[ne].ravel())
 rows.append({'angle':float(ang),'newDirection':int((badD(sv1)&~badD(sv0)).sum()),'newEdge':int(ne.sum()),'newArea':int(bad(ar1m).sum())})
print('pre',len(seed),rows,flush=True)
seed=np.array(sorted(seed),int);assert len(seed)>0
# Include all faces incident to source graph support, not only previously
# changed triangles. Optimization is analytic; exact F32 audit follows.
record=[]
for ring in [1,2,3]:
 ids=seed.copy()
 for _ in range(ring):ids=np.unique(np.r_[ids,Eall[np.isin(Eall,ids).any(1)].ravel()])
 ids=ids[~fix[ids]];nd=3*len(ids);mi=np.full(len(rest),-1,int);mi[ids]=np.arange(len(ids));fs=Ffull[np.isin(Ffull,ids).any(1)];es=Eall[np.isin(Eall,ids).any(1)];Q,ar=basis(rest,fs);le=N(rest[es[:,1]]-rest[es[:,0]])
 # Compact local arrays; independent full geometry still verified later.
 local=np.unique(np.r_[fs.ravel(),es.ravel()]);mi2=np.full(len(rest),-1,int);mi2[local]=np.arange(len(local));f=mi2[fs];e=mi2[es];idsL=mi2[ids];mv=np.full(len(local),-1,int);mv[idsL]=np.arange(len(ids));nF=len(f);nE=len(e);Y=np.stack([v[local]for v in ys]);B0=np.stack([v[local]for v in bases]);S0=np.stack([np.linalg.svd(jgrad(v,f,Q),compute_uv=False)for v in B0]);ER0=N(B0[:,e[:,1]]-B0[:,e[:,0]])/le;AR0=S0[:,:,0]*S0[:,:,1]
 # Fixed reference per-knot bands. Old failure is not corrected by
 # this narrow task, but cannot be worsened below/above old diagnostic.
 hS=np.maximum(1.9992,S0[:,:,0]);lS=np.minimum(.5008,S0[:,:,1]);hE=np.maximum(1.9992,ER0);lE=np.minimum(.5008,ER0);hA=np.full_like(AR0,1.9992);lA=np.full_like(AR0,.5008)
 print('ring',ring,'verts',len(ids),'faces',nF,'edges',nE,flush=True)
 if len(ids)>3000:break
 # start with all 33 exact knots, last zero basis can be skipped
 use=np.arange(32);t=87-angles;weights=np.c_[t,t*t]
 def calc(z,i):
  v=Y[i].copy();d=z.reshape(2,len(ids),3);v[idsL]+=np.einsum('b,bnd->nd',weights[i],d);J=jgrad(v,f,Q);U,s,V=np.linalg.svd(J,full_matrices=False);u=v[e[:,1]]-v[e[:,0]];ln=N(u);er=ln/le;A=s[:,0]*s[:,1];return v,U,s,V,u,ln,er,A
 def cl(a,l,h):return np.minimum(a-l,0)+np.maximum(a-h,0)
 def fun(z):
  out=[]
  for i in use:
   v,U,s,V,u,ln,er,A=calc(z,i);out.extend([np.maximum(s[:,0]-hS[i],0),np.minimum(s[:,1]-lS[i],0),cl(A,lA[i],hA[i]),cl(er,lE[i],hE[i])])
  return np.r_[np.concatenate(out),z*.003]
 def jac(z):
  rs=[];cs=[];vs=[];stride=3*nF+nE
  for j0,i in enumerate(use):
   v,U,s,V,u,ln,er,A=calc(z,i);g0=np.einsum('fd,fk,fkj->fjd',U[:,:,0],V[:,0,:],Q);g1=np.einsum('fd,fk,fkj->fjd',U[:,:,1],V[:,1,:],Q);ga=s[:,1,None,None]*g0+s[:,0,None,None]*g1;ge=u/np.maximum(ln[:,None],1e-30)/le[:,None];o=j0*stride
   def app(a,g,off):
    sel=(mv[a]>=0)&np.any(g!=0,1);j=np.flatnonzero(sel)
    for b in range(2):
     for k in range(3):rs.extend(o+off+j);cs.extend(b*nd+mv[a[sel]]*3+k);vs.extend(g[sel,k]*weights[i,b])
   for j in range(3):
    app(f[:,j],g0[:,j]*(s[:,0]>hS[i])[:,None],0);app(f[:,j],g1[:,j]*(s[:,1]<lS[i])[:,None],nF);app(f[:,j],ga[:,j]*((A<lA[i])|(A>hA[i]))[:,None],2*nF)
   ge*=((er<lE[i])|(er>hE[i]))[:,None];app(e[:,0],-ge,3*nF);app(e[:,1],ge,3*nF)
  rs.extend(np.arange(2*nd)+len(use)*stride);cs.extend(np.arange(2*nd));vs.extend([.003]*(2*nd));return csr_matrix((vs,(rs,cs)),shape=(len(use)*stride+2*nd,2*nd))
 # Use original bands for independent report at all knots in local F32.
 def check(z):
  stats=[]
  for i in range(len(angles)):
   v,*_=calc(z,i);v=(v*S).astype('<f4').astype(float)/S;s=np.linalg.svd(jgrad(v,f,Q),compute_uv=False);er=N(v[e[:,1]]-v[e[:,0]])/le;A=s[:,0]*s[:,1];bad=lambda v:(v<.5)|(v>2);badD=lambda v:(v[:,0]>2)|(v[:,1]<.5);stats.append([int((badD(s)&~badD(S0[i])).sum()),int(bad(er).sum()),int(bad(A).sum())])
  return np.array(stats)
 z=np.zeros(2*nd);print('local pre',check(z).sum(0),flush=True)
 for cap in [.025,.075,.2]:
  st=time.monotonic();opt=least_squares(fun,np.clip(z,-cap,cap),jac=jac,bounds=(-cap,cap),max_nfev=40,ftol=1e-8,gtol=1e-8,xtol=1e-8);z=opt.x;res=check(z);r={'ring':ring,'nodes':len(ids),'cap':cap,'newDirectionSum':int(res[:,0].sum()),'newEdgesSum':int(res[:,1].sum()),'newAreaSum':int(res[:,2].sum()),'maxByKnot':res.max(0).tolist(),'maxCoefficientMm':float(N(z.reshape(-1,3)).max()),'cost':float(opt.cost),'sec':time.monotonic()-st};record.append(r);print(json.dumps(r),flush=True)
  if res.sum()==0:break
 else:continue
 break
# Save candidate coefficients even if unfinished, explicitly research only
coeff=z.reshape(2,len(ids),3);assert not fix[ids].any()
old=np.load(OUT/'guard-temporal-coeff0930.npz');idx=np.unique(np.r_[old['index'],ids]);allcoef=np.zeros((2,len(idx),3));allcoef[:,np.searchsorted(idx,old['index'])]=old['coeff'];allcoef[:,np.searchsorted(idx,ids)]+=coeff;np.savez_compressed(OUT/'guard-temporal-area-coeff0930.npz',index=idx.astype('<u4'),coeff=allcoef)
(OUT/'guard-temporal-area-repair0930.json').write_text(json.dumps({'scope':'Second polynomial candidate fixes absolute area and edge failures, preserving original relative direction diagnostics; independent whole geometry/contact still required.','initial':rows,'runs':record,'coeffSHA':H((OUT/'guard-temporal-area-coeff0930.npz').read_bytes()),'releaseReady':False},indent=2))
