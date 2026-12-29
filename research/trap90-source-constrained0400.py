"""Nonlinear source-local clavicle-transport trial on guarded exact-shape
native upper trapezius 90° endpoint. Targets derive only from neutral
source ray coverage, not stock. Original pins exact. Shape/volume hinge
reserves, graph smoothness; independent strict contact tests required."""
from pathlib import Path
import json,numpy as np,hashlib
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix,csr_matrix
from scipy.sparse.csgraph import dijkstra
R=Path('research');s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
O=Path('/tmp/shoulder0400');X,Y0,F,C=reg['trap'];a=json.load(open(O/'trap-edge-guarded-0.75-0400-audit.json'));assert a['complete'] and not any(a['summary'][k]for k in ['newOther','newOtherUncertain','newSelf','newShared','newBoneOverPoint1','worseBoneOverPoint1'])
qbase=np.load(O/'trap-edge-guarded-0.75-0400.npz');Y=Y0.copy();Y[qbase['index']]=qbase['position'].astype(float)/S;assert np.array_equal(Y[C],Y0[C])
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L0=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ct=X.mean(0)
def fullvol(p):
 q=p-ct;return float(np.einsum('ij,ij->i',q[F[:,0]],np.cross(q[F[:,1]],q[F[:,2]])).sum()/6)
vol0=fullvol(X);volBase=fullvol(Y)
def metric(v):
 e=N(v[E[:,1]]-v[E[:,0]])/L0;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0
 return {'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'volumeRatio':fullvol(v)/vol0}
baseline=metric(Y);assert baseline['edgeBad']==baseline['areaBad']==0
q=np.load(O/'source-ray-targets0400.npz');ray=json.load(open(O/'source-ray0400.json'))['rows'];j=np.array([i for i,k in enumerate(q['row'])if ray[k]['bone']=='clavicle' and ray[k]['neutralFirstCrossMm']<=20]);assert len(j)==52
tri=q['tri'][j];bary=q['bary'][j];target=q['target'][j];core=np.unique(tri);n=len(X)
G=coo_matrix((np.r_[L0,L0],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(n,n)).tocsr();dist=dijkstra(G,directed=False,indices=core,min_only=True)
radius=14.;ids=np.flatnonzero((dist<=radius)&~C);mv=np.full(n,-1,int);mv[ids]=np.arange(len(ids));dim=3*len(ids)
ei=np.flatnonzero(np.isin(E,ids).any(1));fi=np.flatnonzero(np.isin(F,ids).any(1));ee=E[ei];ff=F[fi];L=L0[ei];A=A0[fi]
# Changed-face exact signed-volume derivative, with unaffected constant.
def faceVol(v):
 t=v[ff]-ct;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
constant=volBase-faceVol(Y)
def data(d):
 p=Y.copy();p[ids]+=d.reshape(-1,3);v=p[ee[:,1]]-p[ee[:,0]];u=N(v);er=u/L;aa,bb,cc=p[ff].transpose(1,0,2);p1=bb-aa;p2=cc-aa;cr=np.cross(p1,p2);a=N(cr);ar=a/A;vv=(constant+faceVol(p))/vol0;return p,v,u,er,p1,p2,cr,a,ar,vv
# Fixed linear parts (source target points, vector edge Dirichlet, small displacement).
lambda_s=.08
tgt0=np.einsum('ij,ijk->ik',bary,Y[tri])-target
smooth=np.sqrt(lambda_s/L)
nt=3*len(tri);ns=3*len(ee);nedge=len(ee);nface=len(ff)
Trows=[];Tcols=[];Tvals=[]
for b in range(3):
 for d in range(3):
  m=mv[tri[:,b]]>=0;Trows.extend((3*np.flatnonzero(m)+d).tolist());Tcols.extend((3*mv[tri[m,b]]+d).tolist());Tvals.extend(bary[m,b].tolist())
for b,sgn in [(0,-1),(1,1)]:
 for d in range(3):
  m=mv[ee[:,b]]>=0;Trows.extend((nt+3*np.flatnonzero(m)+d).tolist());Tcols.extend((3*mv[ee[m,b]]+d).tolist());Tvals.extend((sgn*smooth[m]).tolist())
baseRows=nt+ns
shapeWeight=120.
def residual(d):
 p,v,u,er,p1,p2,cr,a,ar,vv=data(d);D=p-Y
 t=(np.einsum('ij,ijk->ik',bary,p[tri])-target).ravel();sm=((D[ee[:,1]]-D[ee[:,0]])*smooth[:,None]).ravel()
 er1=(np.minimum(er-.5015,0)+np.maximum(er-1.9985,0))*shapeWeight
 ar1=(np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0))*shapeWeight
 vr=(min(vv-.9502,0)+max(vv-1.0498,0))*1500
 return np.r_[t,sm,er1,ar1,vr,d*.005]
def jac(d):
 p,v,u,er,p1,p2,cr,a,ar,vv=data(d);z=v/np.maximum(u[:,None],1e-30)/L[:,None];z*=((er<.5015)|(er>1.9985))[:,None]*shapeWeight
 n=cr/np.maximum(a[:,None],1e-30);gb=np.cross(p2,n)/A[:,None];gc=np.cross(n,p1)/A[:,None];ga=-gb-gc;ws=((ar<.5015)|(ar>1.9985))[:,None]*shapeWeight;g=[ga*ws,gb*ws,gc*ws]
 rows=list(Trows);cols=list(Tcols);vals=list(Tvals)
 def app(ids0,gr,off):
  m=mv[ids0]>=0
  for j in range(3):rows.extend((off+np.flatnonzero(m)).tolist());cols.extend((mv[ids0[m]]*3+j).tolist());vals.extend(gr[m,j].tolist())
 app(ee[:,0],-z,baseRows);app(ee[:,1],z,baseRows)
 for j in range(3):app(ff[:,j],g[j],baseRows+nedge)
 off=baseRows+nedge+nface
 if vv<.9502 or vv>1.0498:
  t=p[ff]-ct;grad=np.zeros_like(p)
  for v in range(3):
   i,j=(v+1)%3,(v+2)%3;np.add.at(grad,ff[:,v],np.cross(t[:,i],t[:,j])/6)
  g=grad[ids].ravel()/vol0*1500;rows.extend([off]*dim);cols.extend(range(dim));vals.extend(g.tolist())
 off+=1;rows.extend(range(off,off+dim));cols.extend(range(dim));vals.extend([.005]*dim)
 return csr_matrix((vals,(rows,cols)),shape=(off+dim,dim))
out={'scope':__doc__,'baseline':baseline,'baseDeltaSHA':H((O/'trap-edge-guarded-0.75-0400.npz').read_bytes()),'targetCount':len(j),'active':len(ids),'initialTargetMedianMm':float(np.median(N(tgt0))),'candidates':[],'releaseReady':False}
start=np.zeros(dim)
for lim in [.45,.9,1.5]:
 opt=least_squares(residual,np.clip(start,-lim,lim),jac=jac,bounds=(-lim,lim),max_nfev=100,ftol=1e-8,gtol=1e-8,xtol=1e-8)
 Z=(data(opt.x)[0]*S).astype('<f4').astype(float)/S;assert np.array_equal(Z[C],Y0[C]);met=metric(Z);moves=N(Z-Y);rt=np.einsum('ij,ijk->ik',bary,Z[tri])-target
 where=np.flatnonzero((Z!=Y0).any(1));file=O/f'trap-constrained-{lim:.2f}-0400.npz';np.savez_compressed(file,index=where.astype('<u4'),position=(Z[where]*S).astype('<f4'));row={'axisTrustMm':lim,'nfev':opt.nfev,'success':bool(opt.success),'cost':float(opt.cost),'metrics':met,'changedTotal':len(where),'maxTargetMoveMm':float(moves.max()),'targetMedianMm':float(np.median(N(rt))),'targetP90Mm':float(np.quantile(N(rt),.9)),'deltaSHA':H(file.read_bytes()),'file':file.name}
 out['candidates'].append(row);print(json.dumps(row),flush=True);(O/'trap-constrained0400.json').write_text(json.dumps(out,indent=2));start=opt.x
